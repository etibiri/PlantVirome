# Genome reconstruction

## Scientific rationale
Two reconstruction methods address distinct read structures. Units exploits tandem consensus; Flye uses long-read assembly and is useful when few clean tandem repeats exist.

## Unit-based algorithm
Select the first remaining unit as seed, duplicate its sequence to accommodate circular rotation, align remaining units to that doubled seed and retain the longest qualifying alignment per unit. For a PAF record require $m/b\geq0.85$ and $(q_e-q_s)/L_q\geq0.9$ by default. Use alignment `cs` information to vote over seed positions, including substitutions and indels; insertions and deletions require majority support. Remove members and repeat; clusters with fewer than three units are not emitted. Fewer than 20 input units yields empty assembly by default. The greedy clustering is seed-dependent and not a haplotype reconstruction algorithm.

## Flye algorithm
Run Flye in metagenomic mode with the configured read set: nonhost, qc, raw or viral. Viral mode preselects QC reads with a DIAMOND protein hit, including host-labelled reads. Randomly retain whole reads with probability $p=\min(1,B_{max}/B)$ when a positive base cap is used; the realized total is approximate. Collapse qualifying tandem multimers using TideHunter, filter by original Flye-reported coverage, then polish if configured.

```yaml
assemble:
  method: units
  min_identity: 0.85
  min_cover: 0.9
  min_cluster_units: 3
  min_units: 20
  circ_min_support: 3
  flye_mode: nano-hq
  flye_reads: nonhost
  flye_viral_evalue: 1.0e-5
  flye_max_bases: 20000000
  flye_seed: 1
  flye_collapse_multimers: true
  flye_min_coverage: 15.0
```
## Inputs and outputs
Clean units or selected reads; `assemble/contigs.fasta`, `contigs.tsv` (length, coverage, circular, circ_support). The coverage field is method-dependent: unit support versus Flye depth. Compare with [read mapping](abundance.md) rather than treating these as equivalent.

## Limitations
Close strains can collapse into majority consensus; Flye may misjoin repeats. Subsampling and minimum depth suppress low-support sequences. Protein selection can miss noncoding satellites. Test both methods, retain independent results, inspect raw support and use validated mixtures to estimate sensitivity.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/assemble.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

Kolmogorov M. et al. (2019). Assembly of long, error-prone reads using repeat graphs. [doi:10.1038/s41587-019-0072-8](https://doi.org/10.1038/s41587-019-0072-8).
