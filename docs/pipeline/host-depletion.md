# Host depletion

## Scientific rationale
Host DNA competes for assembly resources. Soft depletion separates rather than deletes reads. Nuclear, organellar or partial reference panels can be used.

## Algorithm
Minimap2 `-c -x map-ont --secondary=no` aligns QC reads to the concatenated host panel. For PAF record $i$, retain it if $m_i/b_i\geq t$, with matches $m_i$ and alignment block length $b_i$. Query coverage uses the union of retained intervals:

$$C_q^{\cup}=\frac{\bigl|\bigcup_i [s_i,e_i)\bigr|}{L_q},\quad L_q > 0.$$

A read is labelled host if $C_q\geq c$. Overlapping intervals are not counted twice. No configured reference means all reads pass to the non-host set.

## Configuration
```yaml
hostdeplete:
  min_identity: 0.8
  min_query_cov: 0.5
```
## Inputs and outputs
`qc/reads.qc.fastq.gz`, `host.references`; outputs `hostdeplete/reads.host.fastq.gz`, `reads.nonhost.fastq.gz`, `stats.json`.

## Interpretation and limitations
Incomplete host panels leave residual host DNA; integrated viral elements and reads sharing substantial host sequence may be depleted. Non-host is not synonymous with viral. Compare host and non-host fractions and preserve both sets. Use independent output directories for sensitivity analyses.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/hostdeplete.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

Li H. (2018). Minimap2: pairwise alignment for nucleotide sequences. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
