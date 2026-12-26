"""Command line interface. Each pipeline step is registered as a subcommand."""
from pathlib import Path

import typer

from . import __version__
from .config import COHORT_STEPS, STEPS, check_config_paths, load_config
from .logging import setup_logging
from .steps import hostdeplete as hostdeplete_step
from .steps import assemble as assemble_step
from .steps import classify as classify_step
from .steps import abundance as abundance_step
from .steps import diversity as diversity_step
from .steps import genbank as genbank_step
from .steps import variety as variety_step
from .steps import download_db as download_db_step
from .steps import download_refs as download_refs_step
from .steps import rca as rca_step
from .steps import satellite as satellite_step
from .steps import species as species_step
from .steps import qc as qc_step
from .steps import annotate as annotate_step
from .steps import deletions as deletions_step
from .steps import polish as polish_step
from .steps import report as report_step
from .slurm import submit as slurm_submit
from .slurm import write_scripts

app = typer.Typer(no_args_is_help=True, help="RCA-Nanopore plant virome pipeline.")


def version_callback(value: bool) -> None:
    """Display the installed PlantVirome version and exit."""
    if value:
        typer.echo(__version__)
        raise typer.Exit()


@app.callback()
def main(
    verbose: bool = typer.Option(
        False,
        "--verbose",
        "-v",
        help="Enable verbose logging.",
    ),
    show_version: bool = typer.Option(
        False,
        "--version",
        "-V",
        callback=version_callback,
        is_eager=True,
        help="Show the installed PlantVirome version and exit.",
    ),
) -> None:
    """RCA-Nanopore plant virome analysis pipeline."""
    import logging

    setup_logging(
        level=logging.DEBUG if verbose else logging.INFO
    )

@app.command()
def version() -> None:
    """Print the version."""
    typer.echo(__version__)


@app.command()
def presets() -> None:
    """Print the directory of the packaged example configs (default, begomovirus, slurm)."""
    typer.echo(Path(__file__).parent / "presets")


@app.command("validate-config")
def validate_config(
    config: Path = typer.Argument(..., exists=True),
    check_paths: bool = typer.Option(False, "--check-paths", help="Check configured input files and directories."),
    steps: str | None = typer.Option(None, "--steps", help="Comma-separated steps; also check required database keys."),
) -> None:
    """Validate YAML schema and, optionally, configured input paths."""
    import yaml

    try:
        cfg = load_config(config)
    except (ValueError, OSError, yaml.YAMLError) as exc:
        typer.echo(f"Invalid configuration: {exc}", err=True)
        raise typer.Exit(1) from None
    selected = None
    if steps is not None:
        selected = [s.strip() for s in steps.split(",")]
        unknown = set(selected) - set(STEPS)
        if unknown:
            raise typer.BadParameter(f"Unknown steps: {sorted(unknown)}", param_hint="--steps")
    if check_paths or selected is not None:
        errors = check_config_paths(cfg, selected)
        if errors:
            for error in errors:
                typer.echo(error, err=True)
            raise typer.Exit(1)
    typer.echo("OK")


@app.command()
def doctor(
    config: Path = typer.Option(None, "--config", help="Optional YAML configuration."),
    steps: str = typer.Option(None, "--steps", help="Comma-separated pipeline steps."),
    json_output: bool = typer.Option(False, "--json", help="Emit machine-readable JSON."),
    strict: bool = typer.Option(False, "--strict", help="Treat warnings as failures."),
    slurm: bool = typer.Option(False, "--slurm", help="Require sbatch on PATH."),
    disk_path: Path = typer.Option(Path("."), "--disk-path", help="Path used for disk-space inspection."),
) -> None:
    """Inspect dependencies, configured resources and the execution environment."""
    import json
    import yaml
    from .doctor import diagnose, exit_code, render

    try:
        cfg = load_config(config) if config is not None else None
        selected = [s.strip() for s in steps.split(",")] if steps is not None else None
        report = diagnose(cfg, selected, slurm, disk_path)
    except (ValueError, OSError, yaml.YAMLError) as exc:
        if json_output:
            typer.echo(json.dumps({"schema_version": 1, "error": str(exc), "exit_code": 2}))
        else:
            typer.echo(f"Invalid diagnostic request: {exc}", err=True)
        raise typer.Exit(2) from None
    code = exit_code(report, strict)
    report["exit_code"] = code
    report["strict"] = strict
    typer.echo(json.dumps(report, indent=2) if json_output else render(report))
    raise typer.Exit(code)


@app.command()
def provenance(
    outdir: Path = typer.Option(Path("results"), help="Pipeline output directory."),
    sample: str = typer.Option(None, help="Sample name; omit for cohort records."),
    step: str = typer.Option(None, help="One canonical pipeline step."),
    json_output: bool = typer.Option(False, "--json", help="Emit machine-readable records."),
) -> None:
    """Read historical provenance attempts; never recalculate pipeline results."""
    import json
    from .provenance import records
    try:
        rows = records(outdir, sample, step)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        typer.echo(f"Cannot read provenance: {exc}", err=True)
        raise typer.Exit(2) from None
    if json_output:
        typer.echo(json.dumps(rows, indent=2))
    else:
        for row in rows:
            typer.echo(f"{row['step']}\t{row['status']}\t{row['started_at']}\t{row['attempt_id']}")
        if not rows:
            typer.echo("No provenance records found; legacy results may not have provenance.")
    if not rows:
        raise typer.Exit(1)


@app.command()
def submit(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: list[str] = typer.Option(..., "--sample", help="Repeat for each sample."),
    steps: str = typer.Option(",".join(STEPS), help="Comma-separated steps."),
    dry_run: bool = typer.Option(False, help="Write scripts but do not call sbatch."),
) -> None:
    """Generate Slurm scripts (and submit them unless --dry-run)."""
    cfg = load_config(config)
    scripts = write_scripts(cfg, sample, steps.split(","), config.resolve(), outdir.resolve())
    for step, smp, path in scripts:
        typer.echo(f"{step}\t{smp or '-'}\t{path}")
    if not dry_run:
        slurm_submit(scripts)



@app.command()
def qc(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    reads: list[Path] = typer.Option(None, help="FASTQ(.gz) files or directories; "
                                     "default: <outdir>/<sample>/input/*.fastq*"),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Adapter trimming, length/quality filtering and read statistics."""
    cfg = load_config(config)
    qc_step.run_qc(cfg, outdir / sample, reads or None, threads or cfg.threads, force)


@app.command()
def hostdeplete(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Split reads into host / non-host using the configured host panel."""
    cfg = load_config(config)
    hostdeplete_step.run_hostdeplete(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def rca(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Split RCA concatemers into unit consensus sequences and flag chimeric reads."""
    cfg = load_config(config)
    rca_step.run_rca(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def assemble(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """De novo assembly of RCA unit consensus sequences, with circularity check."""
    cfg = load_config(config)
    assemble_step.run_assemble(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def classify(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Taxonomic assignment of contigs (DIAMOND blastx + LCA)."""
    cfg = load_config(config)
    classify_step.run_classify(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def abundance(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Map reads to contigs: depth, breadth, relative abundance, chimera check."""
    cfg = load_config(config)
    abundance_step.run_abundance(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def diversity(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: list[str] = typer.Option(None, "--sample",
                                     help="Default: every <outdir>/*/abundance/.done"),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Cohort step: vOTU table, alpha and beta diversity, PCoA."""
    cfg = load_config(config)
    diversity_step.run_diversity(cfg, outdir, sample or None, threads or cfg.threads, force)


@app.command()
def report(
    outdir: Path = typer.Option(Path("results"), exists=True),
    out: Path = typer.Option(None, help="Default: <outdir>/report.html"),
) -> None:
    """Self-contained HTML report: summary tables and figures of all samples in OUTDIR."""
    typer.echo(report_step.run_report(outdir, out))


@app.command()
def genbank(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Contig QC, origin rotation, ORF annotation and GenBank-ready files."""
    cfg = load_config(config)
    genbank_step.run_genbank(cfg.model_copy(update={"threads": threads or cfg.threads}), outdir / sample, force)


@app.command()
def variety(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Host variety markers: organelle variants and coverage (partial by design)."""
    cfg = load_config(config)
    variety_step.run_variety(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def run(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    reads: list[Path] = typer.Option(None, help="FASTQ(.gz) files or directories for qc."),
    steps: str = typer.Option(",".join(s for s in STEPS if s not in COHORT_STEPS),
                              help="Comma-separated; add `diversity` to also run the cohort step "
                                   "(on this sample plus nothing else: use `diversity` for a cohort)."),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False),
) -> None:
    """Run steps locally, in order, for one sample."""
    cfg = load_config(config)
    threads = threads or cfg.threads
    sd = outdir / sample
    todo = {
        "qc": lambda: qc_step.run_qc(cfg, sd, reads or None, threads, force),
        "hostdeplete": lambda: hostdeplete_step.run_hostdeplete(cfg, sd, threads, force),
        "rca": lambda: rca_step.run_rca(cfg, sd, threads, force),
        "assemble": lambda: assemble_step.run_assemble(cfg, sd, threads, force),
        "classify": lambda: classify_step.run_classify(cfg, sd, threads, force),
        "species": lambda: species_step.run_species(cfg, sd, threads, force),
        "satellite": lambda: satellite_step.run_satellite(cfg, sd, threads, force),
        "abundance": lambda: abundance_step.run_abundance(cfg, sd, threads, force),
        "diversity": lambda: diversity_step.run_diversity(cfg, outdir, [sample], threads, force),
        "genbank": lambda: genbank_step.run_genbank(cfg.model_copy(update={"threads": threads}), sd, force),
        "variety": lambda: variety_step.run_variety(cfg, sd, threads, force),
    }
    wanted = steps.split(",")
    if set(wanted) - set(STEPS):
        raise typer.BadParameter(f"unknown steps: {sorted(set(wanted) - set(STEPS))}")
    from .provenance import run_context
    with run_context():
        for step in sorted(wanted, key=STEPS.index):
            todo[step]()


@app.command("download-db")
def download_db(
    outdir: Path = typer.Option(Path("db"), help="Where to write the database."),
    threads: int = typer.Option(4, min=1),
    keep_raw: bool = typer.Option(False, help="Keep downloaded files (they are ~250 MB)."),
) -> None:
    """Download NCBI RefSeq viral proteins + taxdump and build the DIAMOND database."""
    dmnd = download_db_step.run_download_db(outdir, threads)
    if not keep_raw:
        import shutil
        shutil.rmtree(outdir / "raw")
    typer.echo(f"Add to your config:\ndatabases:\n  viral_protein: {dmnd.resolve()}\n"
               f"  taxdump: {(outdir / 'taxdump').resolve()}")


@app.command()
def species(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Species assignment of contigs by nucleotide identity to reference genomes."""
    cfg = load_config(config)
    species_step.run_species(cfg, outdir / sample, threads or cfg.threads, force)


@app.command()
def satellite(
    config: Path = typer.Option(..., exists=True),
    outdir: Path = typer.Option(Path("results")),
    sample: str = typer.Option(...),
    threads: int = typer.Option(None, min=1),
    force: bool = typer.Option(False, help="Re-run even if already done."),
) -> None:
    """Detect satellite DNAs (alpha-, betasatellites ...) among the contigs."""
    cfg = load_config(config)
    satellite_step.run_satellite(cfg, outdir / sample, threads or cfg.threads, force)


@app.command("download-proteins")
def download_proteins(
    refs: Path = typer.Argument(..., exists=True, help="refs.tsv written by download-refs."),
) -> None:
    """Write refs.faa (CDS proteins of the reference genomes) next to refs.tsv, for `annotate`."""
    typer.echo(download_refs_step.run_download_proteins(refs))


@app.command()
def annotate(
    fasta: Path = typer.Argument(..., exists=True, help="Genome contigs (any FASTA)."),
    proteins: Path = typer.Option(..., exists=True, help="refs.faa from download-refs / download-proteins."),
    outdir: Path = typer.Option(Path("annotation")),
    threads: int = typer.Option(4, min=1),
    min_aa: int = typer.Option(60, min=1, help="Shortest ORF called."),
    expect_min_aa: int = typer.Option(100, min=1, help="Reference proteins shorter than this are not required."),
) -> None:
    """Name genes by homology to reference proteins and check each genome for missing/truncated genes."""
    annotate_step.run_annotate(fasta, proteins, outdir, threads, min_aa, expect_min_aa)


@app.command()
def deletions(
    reads: Path = typer.Argument(..., exists=True, help="Reads (FASTQ, e.g. hostdeplete/reads.nonhost.fastq.gz)."),
    refs: Path = typer.Option(..., exists=True, help="Circular reference genomes (FASTA)."),
    outdir: Path = typer.Option(Path("deletions")),
    threads: int = typer.Option(4, min=1),
    min_del: int = typer.Option(200, min=1, help="Smallest deletion called (bp)."),
    min_reads: int = typer.Option(5, min=1, help="Reads needed to call a variant."),
    tol: int = typer.Option(10, min=0, help="Breakpoints this close (bp) are one variant."),
) -> None:
    """Find deleted (defective) molecules of circular genomes from split read alignments."""
    typer.echo(deletions_step.run_deletions(reads, refs, outdir, threads, min_del, min_reads, tol))


@app.command()
def polish(
    contigs: Path = typer.Argument(..., exists=True, help="Sequences to polish (FASTA)."),
    reads: Path = typer.Argument(..., exists=True, help="Reads (FASTQ, e.g. hostdeplete/reads.nonhost.fastq.gz)."),
    model: str = typer.Option(..., help="Medaka model of the basecaller used (medaka tools list_models)."),
    outdir: Path = typer.Option(Path("polish")),
    threads: int = typer.Option(4, min=1),
    circular: bool = typer.Option(True, "--circular/--linear", help="Pad circular genomes so the junction is polished."),
) -> None:
    """Polish sequences with Medaka (optional install: the medaka extra of plantvirome)."""
    typer.echo(polish_step.run_polish(contigs, reads, model, outdir, threads, circular))


@app.command("download-refs")
def download_refs(
    taxon: str = typer.Option(..., help="Genus or other taxon name, e.g. Begomovirus."),
    outdir: Path = typer.Option(Path("db/refs")),
    extra: list[str] = typer.Option([], help="Non-RefSeq accession to add, ACC or ACC=SPECIES_TAXID "
                                    "(repeatable), e.g. AJ717531.1=62079."),
) -> None:
    """Download RefSeq reference genomes of a taxon for the species step."""
    acc = {a.partition("=")[0]: int(a.partition("=")[2] or 0) or None for a in extra}
    fasta = download_refs_step.run_download_refs(taxon, outdir, acc)
    typer.echo(f"Add to your config:\nspecies:\n  reference: {fasta.resolve()}\n  taxon: {taxon}")
