# Circularity and multimer resolution

## Scientific rationale
RCA can amplify a circular genome into a long tandem product; a reconstructed circular contig may therefore contain several copies of the same genome.

## Implementation
Units mode marks a contig circular when its cluster contains at least `circ_min_support` units (default 3). Flye mode reads assembly metadata and optionally replaces a contig with the consensus of a single detected tandem region if the span satisfies the RCA coverage criterion. The support field has different meaning in the two methods: unit count versus repeat-copy evidence in Flye. It is not a count of independent physical molecules.

```yaml
assemble:
  circ_min_support: 3
  flye_collapse_multimers: true
rca:
  min_copies: 2
  min_period: 300
  max_period: 20000
  min_read_cover: 0.8
```
## Outputs and interpretation
Inspect `assemble/contigs.tsv` (`circular`, `circ_support`, `length`) and `contigs.fasta`. Compare putative unit length to expected architecture, check junction-spanning raw reads, coverage uniformity, conserved features and independent assemblies. A circular flag is computational evidence, not proof of covalently closed DNA, infectivity or an intact genome. Repeat collapse can remove real tandem structures. Linearization and origin rotation are coordinate transformations, not biological validation.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/assemble.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
