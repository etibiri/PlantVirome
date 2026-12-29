# Protein-based taxonomic classification

## Algorithm
DIAMOND BLASTx searches translated contigs against a taxonomy-enabled viral protein database (`--frameshift 15`, maximum 25 target sequences, configured sensitivity and E-value). For best bitscore $B_{max}$, keep hits with $B\geq B_{max}(1-t/100)$ for taxonomic LCA. TaxonKit resolves the lowest common ancestor of retained taxids. Query coverage uses the union of intervals across **all returned hits**, not just the top-scoring subset. Identity and E-value are from the best bitscore hit.

```yaml
classify:
  evalue: 1.0e-5
  sensitivity: sensitive
  top_pct: 10.0
  tiers: [[85.0, close], [60.0, related], [35.0, distant]]
```
## Inputs and outputs
`assemble/contigs.fasta`, `databases.viral_protein`, `databases.taxdump`; `classify/taxonomy.tsv` with taxid, name, rank, lineage, best_pident, query_cover, evalue and tier.

## Interpretation
Tiers are protein similarity labels, not calibrated confidence probabilities or formal species thresholds. A conserved protein may resolve only to genus. A no-hit contig may be host, noncoding satellite, artifact or divergent virus. Viral-only databases do not provide a competitive nonviral exclusion test. Record database snapshot and independently examine surprising matches.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/classify.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

Buchfink B. et al. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. [doi:10.1038/s41592-021-01101-x](https://doi.org/10.1038/s41592-021-01101-x). · [TaxonKit](https://github.com/shenwei356/taxonkit)
