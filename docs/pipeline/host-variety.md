# Host organellar marker analysis

## Algorithm
Map all QC reads to `host.variety_references`; parse minimap2 alignment information to accumulate depth and substitution counts. Filter alignments using identity and mapping quality. At position $j$, select the most supported alternate base with count $a_j$. Report an SNV if $D_j\geq d_{min}$ and $a_j/D_j\geq f_{min}$. The consensus uses N below minimum depth, otherwise the reference base unless an alternate passes. Completeness is the fraction of reference positions meeting the depth threshold.

```yaml
variety:
  min_identity: 0.8
  min_mapq: 0
  min_depth: 10
  min_alt_frac: 0.8
  complete_breadth: 0.9
```
## Outputs
`variety/coverage.tsv`, `variants.tsv` (1-based positions), `consensus.fasta`. Coverage below the configured threshold is labelled PARTIAL. No reference skips this step.

## Limitations
Substitutions only; organellar homoplasmy is assumed. Low mapping-quality alignments can include repetitive regions. RCA introduces uneven representation and non-independent copies. These results do not establish cultivar identity without a validated reference haplotype panel and independent genotyping. A reference-filled consensus is not necessarily a complete de novo host genome.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/variety.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
