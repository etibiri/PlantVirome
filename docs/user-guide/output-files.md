# Output files

Each sample has a directory under the selected output root. The following names are from the implementation at snapshot `3975ae9`; optional or intermediate files may be absent depending on configuration and data.

| Directory | Main files | Interpretation |
|---|---|---|
| `qc/` | `reads.qc.fastq.gz`, `stats.json` | Retained reads and QC metrics |
| `hostdeplete/` | `reads.host.fastq.gz`, `reads.nonhost.fastq.gz`, `stats.json` | Mapping-defined host and non-host partitions |
| `rca/` | `units.fasta`, `units.flagged.fasta`, `reads.tsv`, `stats.json` | Clean and flagged repeat consensuses |
| `assemble/` | `contigs.fasta`, `contigs.tsv`, `contigs.prepolish.fasta` (if generated) | Reconstructed sequences and assembly evidence |
| `classify/` | `taxonomy.tsv` | Protein-based taxonomy |
| `species/` | `species.tsv` | Reference-based nucleotide assignments |
| `satellite/` | `satellites.tsv` | Satellite calls when configured |
| `abundance/` | `abundance.tsv`, `chimeras.tsv` | Read support and putative chimeras |
| `genbank/` | `contigs.qc.tsv`, `submission.fsa`, `features.tbl`, `orfs.faa`, `annotation.tsv` | Triage and candidate submission files |
| `variety/` | `variants.tsv`, `coverage.tsv`, `consensus.fasta` | Optional host marker evidence |

Flye mode can generate additional assembly files; raw retention and viral read filtering are mode dependent. A `.done` file signals completion, not scientific success or a positive detection.

## Cohort outputs

Under `results/cohort/diversity/`:

- `votu_table.tsv` and `votus.tsv`: operational viral clusters and their sample-level support.
- `alpha.tsv`: within-sample metrics.
- `beta_*.tsv` and `pcoa_bray_curtis.tsv`: between-sample analysis when sufficient data exist.
- `contamination.tsv`: blank-related evidence when applicable.

Inspect the tables and headers directly; a missing file is different from a zero count. For example:

```bash
head -n 5 results/S01/assemble/contigs.tsv
head -n 5 results/S01/species/species.tsv
head -n 5 results/S01/genbank/contigs.qc.tsv
```

## Scientific review

Cross-reference contig identifiers across tables. Inspect completeness, reference coverage, circularity evidence, read breadth and chimeric support. Distinguish partial genomes from complete components and protein LCA from nucleotide assignments. DNA-A and DNA-B recovered together do not necessarily establish a cognate pair. Host marker coverage can be partial and cannot independently establish cultivar identity without an appropriate panel.

`submission.fsa` and `features.tbl` are candidate inputs for downstream NCBI validation, not an accepted GenBank submission. Review organism, sequence orientation, annotations and collection metadata before using current NCBI submission tools. Do not submit controls or unresolved artifacts as biological genomes.
