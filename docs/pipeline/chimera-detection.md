# Chimera evidence

## Two complementary signals
RCA mode flags reads with multiple repeat regions or insufficient repeat-region coverage (see [RCA consensus](rca-consensus.md)). Abundance mode considers every identity-filtered alignment, independently of final read assignment.

For each read, sum query spans by contig. For any two distinct contigs $a,b$, record a pair if $A_{qa}/L_q\geq f$ and $A_{qb}/L_q\geq f$, where `abundance.chimera_min_frac` defaults to 0.2. A read qualifying for three contigs contributes three pairs. Per-contig chimeric counts sum pair counts, so one read can contribute repeatedly. Query spans need not be disjoint. This is a multi-contig alignment flag, not a breakpoint detector.

## Outputs
`rca/reads.tsv`, `rca/units.flagged.fasta`, `abundance/chimeras.tsv`, and `abundance/abundance.tsv`.

## Interpretation
Template switching, conserved sequence, ambiguous mapping, true recombination or assembly artifacts may all generate these signals. They do not prove interviral recombination. Inspect alignment coordinates, read-level support and independent molecules; use dedicated recombination analysis and orthogonal validation. Do not report summed pair counts as unique chimeric molecules.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/abundance.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
