# Configuration examples

These are starting configurations, not universal biological thresholds. Run from the project root, replace paths with existing files, and validate before execution. Use separate output directories for parameter comparisons.

## Minimal RCA units workflow

```yaml
threads: 8
host:
  name: unspecified
  references: []
databases:
  viral_protein: db/refseq_viral/viral_protein.dmnd
  taxdump: db/refseq_viral/taxdump
qc:
  min_length: 200
  min_quality: 10
rca:
  min_copies: 2
  min_period: 300
  max_period: 20000
assemble:
  method: units
  polish_rounds: 2
```

An empty host panel passes all reads through. Add an appropriate uncompressed host FASTA panel to perform depletion. Empty species and satellite configurations skip those comparisons.

## Begomovirus-focused overrides

Merge the following sections into the previous configuration (do not duplicate YAML keys). Confirm current taxonomic criteria independently; the thresholds below are the packaged begomovirus preset values.

```yaml
rca:
  min_period: 600
  max_period: 3500
species:
  reference: db/begomovirus/refs.fasta
  taxon: Begomovirus
  species_threshold: 0.91
  strain_threshold: 0.94
genbank:
  origin_motif: TAATATTAC
  origin_offset: 7
  orient_by_reference: true
  protein_refs: db/begomovirus/refs.faa
  metadata:
    host: Manihot esculenta
    country: Burkina Faso
```

The origin offset is zero-based within the motif. Replace host and country with verified sample metadata and supply collection dates before submission. Use only reference sequences with the expected component-aware headers. See [species assignment](../pipeline/species-assignment.md).

## Flye alternative

```yaml
assemble:
  method: flye
  flye_mode: nano-hq
  flye_reads: nonhost
  flye_max_bases: 20000000
  flye_seed: 1
  flye_min_coverage: 15.0
  flye_collapse_multimers: true
  polish_rounds: 2
```

Set `flye_reads: raw` before QC if raw reads must be retained. `viral` requires the protein database and can miss noncoding satellites. For high-accuracy reads, compare polishing against unpolished sequences rather than assuming improvement.

## Satellite screening without a species threshold

```yaml
satellite:
  groups:
    delta:
      reference: db/deltasatellites/refs.fasta
      min_length: 500
      max_length: 1000
      species_threshold: null
```

The length window is an illustrative hypothesis, not an exhaustive definition. The reference must already exist. A null threshold reports relatedness, not a species assignment. Choose separate groups for different satellite families.

## Cohort and negative controls

```yaml
diversity:
  cluster_identity: 0.90
  cluster_min_cover: 0.80
  min_contig_length: 1000
  exclude_unclassified: false
  blanks: [blank01]
  blank_ratio: 10.0
```

Include blank01 in the processed sample set. Short satellites below the minimum length are excluded. Blank-associated vOTUs are flagged, not automatically removed. Keep at least one nonblank sample. Run cohort diversity before final GenBank preparation if blank flags are to be considered.

## Slurm resource overrides

```yaml
slurm:
  partition: null
  account: null
  setup:
    - 'source "$HOME/miniforge3/etc/profile.d/conda.sh"'
    - 'conda activate plantvirome'
  default:
    cpus: 4
    mem_gb: 16
    time: '04:00:00'
  steps:
    assemble:
      cpus: 8
      mem_gb: 32
      time: '08:00:00'
```

Adapt partition, account, setup and memory to your cluster. Stage reads under the output directory for each sample; `submit` does not accept `--reads`.

```bash
plantvirome validate-config project.yaml
plantvirome submit --config project.yaml --outdir results --sample s1 --sample blank01 --dry-run
```
