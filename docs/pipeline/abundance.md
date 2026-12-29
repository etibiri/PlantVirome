# Read support and semi-quantitative abundance

## Algorithm
Non-host reads are aligned to contigs with minimap2 `map-ont --secondary=no`. Filter each PAF record by identity. For read $q$ and contig $c$, sum query spans $A_{qc}=\sum_i(q_{ei}-q_{si})$. Assign the read to the contig with largest sum if $A_{qc}/L_q\geq0.5$ by default. Overlapping spans are not deduplicated. Depth increments every position in each assigned reference interval (not a base-resolved CIGAR pileup).

$$\bar D_c=\frac{1}{L_c}\sum_j D_{cj},\quad B_c=\frac{1}{L_c}\sum_j\mathbf{1}(D_{cj}>0),\quad CV_c=\frac{\sigma_{\mathrm{pop}}(D_c)}{\bar D_c} \quad (L_c > 0,\; \bar D_c > 0).$$

CV is zero when mean depth is zero. Detection requires $B_c\geq0.9$ by default. Relative abundance is $\bar D_c/\sum_{k\in detected}\bar D_k$ for detected contigs, otherwise zero.

```yaml
abundance:
  min_identity: 0.8
  min_read_cover: 0.5
  min_breadth: 0.9
  chimera_min_frac: 0.2
```
## Outputs
`abundance/abundance.tsv` (reads, mean_depth, depth_cv, breadth, detected, rel_abundance, chimeric_reads); `chimeras.tsv`.

## Limitations
RCA amplification and concatemer length distort depth. Competitive mapping to close genomes is ambiguous; a single read is assigned to one best contig, not probabilistically allocated. Reference spans include gaps. Relative abundance is conditional on recovered detected contigs and is not viral load or prevalence. Use calibrated spike-ins or independent qPCR for quantitative claims.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/abundance.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
