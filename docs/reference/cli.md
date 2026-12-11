# Command-line reference

Generated from `src/plantvirome/cli.py` and `config.py`. The installed CLI help is authoritative for parser behavior.

```bash
plantvirome --help
plantvirome COMMAND --help
```

Global options precede the command. `--version` and `-V` are development features, not available in stable 0.1.2. `version` works in both.

Canonical step order: qc → hostdeplete → rca → assemble → classify → species → satellite → abundance → diversity → genbank → variety.

Repeated options accept one value per occurrence. Boolean options below show their positive form; inspect `--help` for automatically generated negative forms.

For `run`, the default step list excludes `diversity`; `submit` includes every canonical step. Explicit `--steps` values are comma-separated without spaces. The scheduler sorts these into canonical order, but does not insert omitted prerequisites.

The default input when `--reads` is omitted is `<outdir>/<sample>/input/`. `--force` does not invalidate downstream markers. `genbank --threads` overrides YAML threads for CheckV and reference-protein annotation, including when invoked through `run`.

## Global options

RCA-Nanopore plant virome analysis pipeline.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--verbose, -v` | `bool` | `False` | Enable verbose logging. |
| `--version, -V` | `bool` | `False` | Show the installed PlantVirome version and exit. |

## version

Print the version.

```bash
plantvirome version --help
```

## presets

Print the directory of the packaged example configs (default, begomovirus, slurm).

```bash
plantvirome presets --help
```

## validate-config

Validate YAML schema and, optionally, configured input paths.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `CONFIG` | `Path` | `required` | YAML configuration file |
| `--check-paths` | `bool` | `False` | Check configured input files and directories. |
| `--steps` | `str &#124; None` | `None` | Comma-separated steps; also check required database keys. |

```bash
plantvirome validate-config --help
```

## doctor

Inspect dependencies, configured resources and the execution environment.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `None` | Optional YAML configuration. |
| `--steps` | `str` | `None` | Comma-separated pipeline steps. |
| `--json` | `bool` | `False` | Emit machine-readable JSON. |
| `--strict` | `bool` | `False` | Treat warnings as failures. |
| `--slurm` | `bool` | `False` | Require sbatch on PATH. |
| `--disk-path` | `Path` | `.` | Path used for disk-space inspection. |

```bash
plantvirome doctor --help
```

## provenance

Read historical provenance attempts; never recalculate pipeline results.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--outdir` | `Path` | `results` | Pipeline output directory. |
| `--sample` | `str` | `None` | Sample name; omit for cohort records. |
| `--step` | `str` | `None` | One canonical pipeline step. |
| `--json` | `bool` | `False` | Emit machine-readable records. |

```bash
plantvirome provenance --help
```

## submit

Generate Slurm scripts (and submit them unless --dry-run).

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `list[str]` | `required` | Repeat for each sample. |
| `--steps` | `str` | `qc, hostdeplete, rca, assemble, classify, species, satellite, abundance, diversity, genbank, variety` | Comma-separated steps. |
| `--dry-run` | `bool` | `False` | Write scripts but do not call sbatch. |

```bash
plantvirome submit --help
```

## qc

Adapter trimming, length/quality filtering and read statistics.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--reads` | `list[Path]` | `None` | FASTQ(.gz) files or directories; default: <outdir>/<sample>/input/*.fastq* |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome qc --help
```

## hostdeplete

Split reads into host / non-host using the configured host panel.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome hostdeplete --help
```

## rca

Split RCA concatemers into unit consensus sequences and flag chimeric reads.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome rca --help
```

## assemble

De novo assembly of RCA unit consensus sequences, with circularity check.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome assemble --help
```

## classify

Taxonomic assignment of contigs (DIAMOND blastx + LCA).

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome classify --help
```

## abundance

Map reads to contigs: depth, breadth, relative abundance, chimera check.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome abundance --help
```

## diversity

Cohort step: vOTU table, alpha and beta diversity, PCoA.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `list[str]` | `all completed abundance samples` | Default: every <outdir>/*/abundance/.done |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome diversity --help
```

## report

Self-contained HTML report: summary tables and figures of all samples in OUTDIR.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--outdir` | `Path` | `results` | Output directory |
| `--out` | `Path` | `None` | Default: <outdir>/report.html |

```bash
plantvirome report --help
```

## genbank

Contig QC, origin rotation, ORF annotation and GenBank-ready files.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome genbank --help
```

## variety

Host variety markers: organelle variants and coverage (partial by design).

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome variety --help
```

## run

Run steps locally, in order, for one sample.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--reads` | `list[Path]` | `None` | FASTQ(.gz) files or directories for qc. |
| `--steps` | `str` | `qc, hostdeplete, rca, assemble, classify, species, satellite, abundance, genbank, variety` | Comma-separated; add `diversity` to also run the cohort step (on this sample plus nothing else: use `diversity` for a cohort). |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Repeat selected completed step(s) |

```bash
plantvirome run --help
```

## download-db

Download NCBI RefSeq viral proteins + taxdump and build the DIAMOND database.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--outdir` | `Path` | `db` | Where to write the database. |
| `--threads` | `int` | `4` | CPU threads |
| `--keep-raw` | `bool` | `False` | Keep downloaded files (they are ~250 MB). |

```bash
plantvirome download-db --help
```

## species

Species assignment of contigs by nucleotide identity to reference genomes.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome species --help
```

## satellite

Detect satellite DNAs (alpha-, betasatellites ...) among the contigs.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--config` | `Path` | `required` | YAML configuration file |
| `--outdir` | `Path` | `results` | Output directory |
| `--sample` | `str` | `required` | Sample identifier |
| `--threads` | `int` | `YAML threads` | CPU threads |
| `--force` | `bool` | `False` | Re-run even if already done. |

```bash
plantvirome satellite --help
```

## download-proteins

Write refs.faa (CDS proteins of the reference genomes) next to refs.tsv, for `annotate`.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `REFS` | `Path` | `required` | refs.tsv written by download-refs. |

```bash
plantvirome download-proteins --help
```

## annotate

Name genes by homology to reference proteins and check each genome for missing/truncated genes.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `FASTA` | `Path` | `required` | Genome contigs (any FASTA). |
| `--proteins` | `Path` | `required` | refs.faa from download-refs / download-proteins. |
| `--outdir` | `Path` | `annotation` | Output directory |
| `--threads` | `int` | `4` | CPU threads |
| `--min-aa` | `int` | `60` | Shortest ORF called. |
| `--expect-min-aa` | `int` | `100` | Reference proteins shorter than this are not required. |

```bash
plantvirome annotate --help
```

## download-refs

Download RefSeq reference genomes of a taxon for the species step.

| Argument / option | Python type | Default / requirement | Description |
|---|---|---|---|
| `--taxon` | `str` | `required` | Genus or other taxon name, e.g. Begomovirus. |
| `--outdir` | `Path` | `db/refs` | Output directory |
| `--extra` | `list[str]` | `[]` | Non-RefSeq accession to add, ACC or ACC=SPECIES_TAXID (repeatable), e.g. AJ717531.1=62079. |

```bash
plantvirome download-refs --help
```

