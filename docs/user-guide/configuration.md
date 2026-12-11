# Configuration

The YAML schema is defined in `src/plantvirome/config.py`. Unknown keys in structured sections are rejected. Use the packaged examples as a starting point; the begomovirus and Slurm presets are fragments to merge deliberately, not independent profiles automatically selected by the CLI.

```bash
cp "$(plantvirome presets)/default.yaml" config.yaml
plantvirome validate-config config.yaml
```

## Example: RCA-enriched begomovirus data

Replace paths with existing files and build the databases first. This is an illustrative configuration, not a universal diagnostic protocol.

```yaml
threads: 8
host:
  name: Manihot esculenta
  references: [host/host.fa]
databases:
  viral_protein: db/viral/viral_protein.dmnd
  taxdump: db/viral/taxdump
qc:
  min_length: 200
  min_quality: 10
  trim_adapters: true
rca:
  min_copies: 2
  min_period: 600
  max_period: 3500
  min_read_cover: 0.8
assemble:
  method: units
  min_identity: 0.85
  min_cover: 0.9
  polish_rounds: 2
species:
  reference: db/begomovirus/refs.fasta
  taxon: Begomovirus
  species_threshold: 0.91
  strain_threshold: 0.94
genbank:
  origin_motif: TAATATTAC
  origin_offset: 7
  metadata:
    host: Manihot esculenta
```

The example uses the implemented begomovirus thresholds; confirm current taxonomic criteria and component-specific applicability. The species step is reference dependent and a best alignment is not a formal taxonomic decision. An empty host panel passes all QC reads through; incomplete panels leave host reads. Host-like viral sequences can be removed from the non-host fraction.

## Configuration sections

| Section | Purpose |
|---|---|
| `host`, `hostdeplete` | Host reference panel and mapping thresholds |
| `databases`, `classify` | Taxonomy-aware DIAMOND and LCA |
| `qc`, `rca`, `assemble` | Filtering, repeat extraction, reconstruction and polishing |
| `species`, `satellite` | Optional nucleotide reference assignments |
| `abundance`, `diversity` | Read support and cohort clustering |
| `genbank` | Triage, origin, annotation and metadata |
| `variety` | Optional organelle/marker SNVs |
| `slurm`, `threads` | Compute resources |

Identity and coverage fractions are normally expressed as 0–1; `classify.tiers` uses protein identity percentages. `genbank.checkv_max_contamination` is a percentage. Inspect the schema before changing values.

## Satellite groups

```yaml
satellite:
  groups:
    delta:
      reference: db/delta/refs.fasta
      min_length: 500
      max_length: 900
      species_threshold: 0.91
```

This illustrative size window is for small deltasatellite candidates; tune it for the target group and verify the threshold. Build the appropriate reference database first. Without groups the step is skipped. Protein-only screening cannot reliably capture noncoding satellites.

`validate-config` validates the schema by default. Use `plantvirome validate-config config.yaml --check-paths` to check configured input paths, or `--steps classify,assemble` to also require applicable database keys. Neither mode validates database content, executable availability or the biological appropriateness of thresholds. See [Databases](../getting-started/databases.md) and [Assembly strategies](assembly-strategies.md).
