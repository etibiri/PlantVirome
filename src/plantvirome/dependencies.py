"""Scientific dependency projections for PlantVirome.

The dependency registry identifies configuration parameters that may
influence the computational results of each pipeline step.

The registry is independent of provenance recording and cache storage.

Projections are intentionally conservative: unnecessary recomputation
is preferable to silently reusing scientifically stale results.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .config import Config, STEPS
from .fingerprint import canonical_digest


DEPENDENCY_SCHEMA_VERSION = 1

# Steps whose results do not depend on the thread count: minimap2 output is
# reproducible across -t and the rest is single-threaded Python. Their cache
# key ignores threads, so `submit` (per-step threads) and `run` (config threads)
# share one cache. Every other step keeps threads in its key because an external
# tool (assembler, aligner with heuristics) may change results with it.
THREAD_INDEPENDENT_STEPS = frozenset({"species", "satellite", "abundance", "variety"})


# ============================================================
# STEP VALIDATION
# ============================================================

def validate_step(step: str) -> None:
    """Raise an error for an unknown pipeline step."""

    if step not in STEPS:
        raise ValueError(
            f"Unknown PlantVirome step: {step}"
        )


# ============================================================
# CONDITIONAL DEPENDENCIES
# ============================================================

def retains_raw_reads(cfg: Config) -> bool:
    """Return whether QC must retain unfiltered raw reads."""

    return (
        cfg.assemble.method == "flye"
        and cfg.assemble.flye_reads == "raw"
    )


def is_configured(step: str, cfg: Config) -> bool:
    """Return whether an optional pipeline step is configured."""

    validate_step(step)

    if step == "species":
        return cfg.species.reference is not None

    if step == "satellite":
        return bool(cfg.satellite.groups)

    if step == "variety":
        return bool(cfg.host.variety_references)

    return True


# ============================================================
# COMPUTATIONAL PARAMETERS
# ============================================================

def effective_threads(
    cfg: Config,
    threads: int | None = None,
) -> int:
    """Resolve the effective thread count."""

    value = cfg.threads if threads is None else threads

    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError("threads must be an integer")

    if value < 1:
        raise ValueError("threads must be >= 1")

    return value


# ============================================================
# CONFIGURATION PROJECTION
# ============================================================

def configuration_projection(
    step: str,
    cfg: Config,
    *,
    threads: int | None = None,
) -> dict[str, Any]:
    """Return the relevant configuration for a pipeline step.

    Provenance, cache policy and Slurm scheduling configuration are
    excluded from the scientific projection.

    Effective thread counts are retained conservatively because
    multithreaded external tools may produce different results
    under different execution settings, except for the steps in
    THREAD_INDEPENDENT_STEPS. The thread count is still validated.
    """

    validate_step(step)

    effective_threads(cfg, threads)          # reject invalid values for every step
    data = cfg.model_dump(mode="json")

    projection: dict[str, Any] = {
        "dependency_schema_version": DEPENDENCY_SCHEMA_VERSION,
        "step": step,
        "threads": (
            None if step in THREAD_INDEPENDENT_STEPS
            else effective_threads(cfg, threads)
        ),
        "configured": is_configured(step, cfg),
        "parameters": data[step],
    }

    # --------------------------------------------------------
    # QC
    # --------------------------------------------------------

    if step == "qc":

        projection["retain_raw_reads"] = (
            retains_raw_reads(cfg)
        )

    # --------------------------------------------------------
    # HOST DEPLETION
    # --------------------------------------------------------

    elif step == "hostdeplete":

        projection["host_references"] = (
            data["host"]["references"]
        )

    # --------------------------------------------------------
    # ASSEMBLY
    # --------------------------------------------------------

    elif step == "assemble":

        assembly = cfg.assemble

        if assembly.method == "flye":

            if assembly.flye_collapse_multimers:

                projection["rca"] = data["rca"]

            if assembly.flye_reads == "viral":

                projection["viral_protein"] = (
                    data["databases"].get("viral_protein")
                )

                projection["classification_sensitivity"] = (
                    cfg.classify.sensitivity
                )

    # --------------------------------------------------------
    # CLASSIFICATION
    # --------------------------------------------------------

    elif step == "classify":

        projection["databases"] = {
            "viral_protein": (
                data["databases"].get("viral_protein")
            ),
            "taxdump": (
                data["databases"].get("taxdump")
            ),
        }

    # --------------------------------------------------------
    # GENBANK
    # --------------------------------------------------------

    elif step == "genbank":

        projection["species_taxon"] = cfg.species.taxon

    # --------------------------------------------------------
    # HOST VARIETY
    # --------------------------------------------------------

    elif step == "variety":

        projection["variety_references"] = (
            data["host"]["variety_references"]
        )

    return projection


# ============================================================
# DETERMINISTIC CONFIGURATION FINGERPRINT
# ============================================================

def configuration_digest(
    step: str,
    cfg: Config,
    *,
    threads: int | None = None,
) -> str:
    """Return the SHA-256 digest of relevant configuration."""

    projection = configuration_projection(
        step,
        cfg,
        threads=threads,
    )

    return canonical_digest(projection)


# ============================================================
# PHYSICAL RESOURCE DEPENDENCIES
# ============================================================

@dataclass(frozen=True)
class StepResources:
    """Declared physical resources used by a pipeline step.

    Optional inputs may legitimately be absent.

    Conditional outputs are possible retained outputs whose
    presence depends on configuration or biological data.

    These declarations do not by themselves establish cache validity.
    """

    required_inputs: tuple[Path, ...] = ()
    optional_inputs: tuple[Path, ...] = ()
    databases: tuple[Path, ...] = ()

    required_outputs: tuple[Path, ...] = ()
    conditional_outputs: tuple[Path, ...] = ()

    samples: tuple[str, ...] = ()

    missing_database_keys: tuple[str, ...] = ()


def unique_paths(paths) -> tuple[Path, ...]:
    """Remove duplicate paths while preserving their order."""

    return tuple(
        dict.fromkeys(Path(p) for p in paths)
    )


def step_output_directory(
    step: str,
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
) -> Path:
    """Resolve the output directory of a sample or cohort step."""

    validate_step(step)

    if step == "diversity":

        if outdir is None:
            raise ValueError(
                "outdir is required for diversity"
            )

        return Path(outdir) / "cohort" / "diversity"

    if sampledir is None:
        raise ValueError(
            f"sampledir is required for {step}"
        )

    return Path(sampledir) / step


def resolve_cohort_samples(
    outdir: Path,
    samples: list[str] | None = None,
) -> tuple[str, ...]:
    """Resolve cohort membership using current pipeline semantics."""

    root = Path(outdir)

    selected = (
        list(samples)
        if samples
        else sorted(
            p.parent.parent.name
            for p in root.glob("*/abundance/.done")
        )
    )

    for sample in selected:

        if (
            not isinstance(sample, str)
            or not sample
            or sample in (".", "..")
            or Path(sample).name != sample
            or "\x00" in sample
        ):
            raise ValueError(
                f"Invalid sample identifier: {sample!r}"
            )

    if len(selected) != len(set(selected)):
        raise ValueError("Duplicate cohort samples")

    return tuple(selected)


def resolve_read_files(
    sampledir: Path,
    reads: list[Path] | None = None,
) -> tuple[Path, ...]:
    """Resolve FASTQ inputs using the current QC discovery rules."""

    paths = reads or [
        Path(sampledir) / "input"
    ]

    files = []

    for value in paths:

        path = Path(value)

        if path.is_dir():

            files.extend(
                sorted(
                    f
                    for f in path.iterdir()
                    if ".fastq" in f.name
                    or ".fq" in f.name
                )
            )

        else:

            # Keep missing explicit paths so the cache
            # validator can detect unavailable resources.
            files.append(path)

    # Input order and repeated explicit files must be preserved.
    return tuple(files)


# ============================================================
# STEP RESOURCE REGISTRY
# ============================================================

def step_resources(
    step: str,
    cfg: Config,
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads: list[Path] | None = None,
    samples: list[str] | None = None,
) -> StepResources:
    """Declare physical dependencies for a pipeline step."""

    validate_step(step)

    output = step_output_directory(
        step,
        sampledir=sampledir,
        outdir=outdir,
    )

    sd = (
        Path(sampledir)
        if sampledir is not None
        else None
    )

    required = []
    optional = []
    databases = []

    outputs = []
    conditional = []

    missing_db = []

    selected_samples = ()

    def inp(*names):
        required.extend(
            sd / name for name in names
        )

    def opt(*names):
        optional.extend(
            sd / name for name in names
        )

    def result(*names):
        outputs.extend(
            output / name for name in names
        )

    def conditional_result(*names):
        conditional.extend(
            output / name for name in names
        )

    def database(*keys):

        for key in keys:

            if key in cfg.databases:
                databases.append(
                    cfg.databases[key]
                )
            else:
                missing_db.append(key)

    # --------------------------------------------------------
    # QC
    # --------------------------------------------------------

    if step == "qc":

        required.extend(
            resolve_read_files(sd, reads)
        )

        result(
            "reads.qc.fastq.gz",
            "stats.json",
        )

        if retains_raw_reads(cfg):
            result("raw.fastq.gz")

    # --------------------------------------------------------
    # HOST DEPLETION
    # --------------------------------------------------------

    elif step == "hostdeplete":

        inp("qc/reads.qc.fastq.gz")

        databases.extend(
            cfg.host.references
        )

        result(
            "reads.nonhost.fastq.gz",
            "reads.host.fastq.gz",
            "stats.json",
        )

    # --------------------------------------------------------
    # RCA
    # --------------------------------------------------------

    elif step == "rca":

        inp(
            "hostdeplete/reads.nonhost.fastq.gz"
        )

        result(
            "units.fasta",
            "units.flagged.fasta",
            "reads.tsv",
            "stats.json",
        )

    # --------------------------------------------------------
    # ASSEMBLY
    # --------------------------------------------------------

    elif step == "assemble":

        assembly = cfg.assemble

        if assembly.method == "units":

            inp("rca/units.fasta")

        else:

            source = {
                "nonhost": (
                    "hostdeplete/reads.nonhost.fastq.gz"
                ),
                "qc": "qc/reads.qc.fastq.gz",
                "raw": "qc/raw.fastq.gz",
                "viral": "qc/reads.qc.fastq.gz",
            }

            inp(source[assembly.flye_reads])

            if assembly.flye_reads == "viral":

                database("viral_protein")

        if (
            assembly.polish_rounds
            or assembly.polish_medaka_model
        ):

            # Current assembly implementation can skip
            # polishing when nonhost reads are unavailable.
            opt(
                "hostdeplete/reads.nonhost.fastq.gz"
            )

            conditional_result(
                "contigs.prepolish.fasta"
            )

        result(
            "contigs.fasta",
            "contigs.tsv",
        )

    # --------------------------------------------------------
    # CLASSIFICATION
    # --------------------------------------------------------

    elif step == "classify":

        inp("assemble/contigs.fasta")

        database(
            "viral_protein",
            "taxdump",
        )

        result("taxonomy.tsv")

        conditional_result(
            "diamond.tsv"
        )

    # --------------------------------------------------------
    # SPECIES
    # --------------------------------------------------------

    elif step == "species":

        if is_configured(step, cfg):

            inp("assemble/contigs.fasta")

            databases.append(
                cfg.species.reference
            )

            result("species.tsv")

    # --------------------------------------------------------
    # SATELLITE
    # --------------------------------------------------------

    elif step == "satellite":

        if is_configured(step, cfg):

            inp("assemble/contigs.fasta")

            opt("classify/taxonomy.tsv")

            databases.extend(
                group.reference
                for group in cfg.satellite.groups.values()
            )

            result("satellites.tsv")

    # --------------------------------------------------------
    # ABUNDANCE
    # --------------------------------------------------------

    elif step == "abundance":

        inp(
            "assemble/contigs.fasta",
            "hostdeplete/reads.nonhost.fastq.gz",
        )

        result(
            "abundance.tsv",
            "chimeras.tsv",
        )

    # --------------------------------------------------------
    # DIVERSITY
    # --------------------------------------------------------

    elif step == "diversity":

        root = Path(outdir)

        selected_samples = resolve_cohort_samples(
            root,
            samples,
        )

        for sample in selected_samples:

            directory = root / sample

            required.extend([
                directory / "assemble/contigs.fasta",
                directory / "abundance/abundance.tsv",
            ])

            optional.append(
                directory / "classify/taxonomy.tsv"
            )

            if cfg.diversity.exclude_unclassified:

                optional.extend([
                    directory / "species/species.tsv",
                    directory / "satellite/satellites.tsv",
                ])

        result(
            "votu_table.tsv",
            "votus.tsv",
            "alpha.tsv",
        )

        if any(
            sample in cfg.diversity.blanks
            for sample in selected_samples
        ):

            result("contamination.tsv")

        conditional_result(
            "beta_bray_curtis.tsv",
            "beta_jaccard.tsv",
            "beta_aitchison.tsv",
            "pcoa_bray_curtis.tsv",
        )

    # --------------------------------------------------------
    # GENBANK
    # --------------------------------------------------------

    elif step == "genbank":

        inp("assemble/contigs.fasta")

        opt(
            "assemble/contigs.tsv",
            "classify/taxonomy.tsv",
            "abundance/abundance.tsv",
            "species/species.tsv",
            "satellite/satellites.tsv",
        )

        optional.append(
            sd.parent
            / "cohort"
            / "diversity"
            / "contamination.tsv"
        )

        genbank = cfg.genbank

        if genbank.metadata_csv is not None:

            required.append(
                genbank.metadata_csv
            )

        if genbank.checkv_db is not None:

            databases.append(
                genbank.checkv_db
            )

            conditional_result(
                "checkv/quality_summary.tsv"
            )

        if genbank.protein_refs is not None:

            databases.append(
                genbank.protein_refs
            )

        result(
            "submission.fsa",
            "features.tbl",
            "orfs.faa",
            "annotation.tsv",
            "contigs.qc.tsv",
        )

    # --------------------------------------------------------
    # HOST VARIETY
    # --------------------------------------------------------

    elif step == "variety":

        if is_configured(step, cfg):

            inp("qc/reads.qc.fastq.gz")

            databases.extend(
                cfg.host.variety_references
            )

            result(
                "coverage.tsv",
                "variants.tsv",
                "consensus.fasta",
            )

    # Required dependencies take precedence when a file
    # is declared both required and optional.
    required_paths = (
        tuple(required)
        if step == "qc"
        else unique_paths(required)
    )

    required_set = set(required_paths)

    optional_paths = unique_paths(
        p for p in optional
        if p not in required_set
    )

    return StepResources(
        required_inputs=required_paths,
        optional_inputs=optional_paths,
        databases=unique_paths(databases),
        required_outputs=unique_paths(outputs),
        conditional_outputs=unique_paths(conditional),
        samples=selected_samples,
        missing_database_keys=tuple(missing_db),
    )
