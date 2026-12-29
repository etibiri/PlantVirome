# GenBank preparation and quality triage

## Algorithm
Combine contig metadata, protein taxonomy, nucleotide species and satellite calls, abundance and optional cohort contamination/CheckV evidence. Apply length and ambiguity checks, depth and taxonomic review, circularity, chimera evidence and organism resolution. Status is reject if rejection reasons exist, review if review reasons exist, otherwise submit. Annotation can subsequently move candidates to review. Only submit sequences enter submission files.

```yaml
genbank:
  min_length: 200
  max_n_fraction: 0.01
  min_depth: 20.0
  allowed_tiers: [close, related]
  submit_partial: false
  max_chimeric_fraction: 0.5
  origin_motif: null
  origin_offset: 0
  origin_max_mismatch: 0
  orient_by_reference: false
  min_orf_aa: 60
  checkv_db: null
  checkv_max_contamination: 10.0
```
## Orientation and coordinates
For eligible circular contigs, scan for the configured motif over both strands (or reference-oriented strand when configured), exact matches first, then permitted substitutions. A unique match defines rotation; absent or ambiguous matches generate notes/review evidence. Reference orientation can provide a fallback origin. For begomovirus DNA-A the motif `TAATATTAC` with offset 7 begins at AC, but do not apply this convention indiscriminately to other genomes. CheckV completeness is informational; contamination and host gene evidence can trigger review.

## Outputs
`genbank/contigs.qc.tsv`, `submission.fsa`, `features.tbl`, `orfs.faa`, `annotation.tsv`. Provide accurate sample metadata, review proposed organism names and coordinates, and validate using current NCBI submission tools. A submit status is a local software decision, not GenBank acceptance. Cohort contamination flags are only available after diversity has run; force the GenBank step again if necessary.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/genbank.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[NCBI GenBank submission](https://www.ncbi.nlm.nih.gov/genbank/submit/). · Nayfach S. et al. (2021). CheckV assesses the quality and completeness of metagenome-assembled viral genomes. [doi:10.1038/s41587-020-00774-7](https://doi.org/10.1038/s41587-020-00774-7).
