# Cohort diversity and vOTUs

## Algorithm
Select detected contigs at least 1000 bp long by default. Optional `exclude_unclassified` retains contigs with qualifying taxonomic evidence. All-vs-all minimap2 `asm20 -c -X` comparisons aggregate directed PAF pieces. Connect pairs with summed matches/block length at least `cluster_identity` and summed query span divided by the longer contig length (capped at one) at least `cluster_min_cover`. Union-find produces connected components, so A–B–C chaining is possible even when A and C fail the threshold. The longest contig represents each vOTU. Sum contig mean depths within each sample and vOTU.

## Alpha diversity
For positive depth proportions $p_i=x_i/\sum_j x_j$ and richness $S$:

$$H=-\sum_i p_i\ln p_i,\quad D_{\mathrm{simp}}=1-\sum_i p_i^2,\quad J_{\mathrm{even}}=\frac{H}{\ln S} \quad (S \ge 2,\; \sum_i p_i = 1).$$

Pielou is NA for $S\leq1$. The read-count Chao1 variant is $S+f_1(f_1-1)/(2(f_2+1))$, where $f_1,f_2$ count vOTUs with one or two assigned reads; RCA reads violate independence assumptions.

## Beta diversity and ordination
Bray–Curtis uses row-normalized depth proportions: $BC=\sum|p_i-q_i|/\sum(p_i+q_i)$. Jaccard uses binary detections. Aitchison distance is Euclidean distance between centered log-ratios after adding half the smallest positive depth in the analyzed matrix to every entry. PCoA on Bray–Curtis (a semimetric, not necessarily Euclidean) eigendecomposes $-J_c (D^{\circ 2}) J_c / 2$ with $J_c = I_n - \mathbf{1}\mathbf{1}^T/n$; clipping negative eigenvalues yields a Euclidean projection rather than an isometric embedding, and explained-variance denominators should be reported explicitly (e.g., $\sum \lambda_k^+$ vs. $\sum |\lambda_k|$). Matrix-level Aitchison pseudo-counts also make CLR distances cohort-dependent (breaking strict subcompositional invariance). Beta requires two nonempty biological samples; PCoA requires three.

```yaml
diversity:
  cluster_identity: 0.90
  cluster_min_cover: 0.80
  min_contig_length: 1000
  exclude_unclassified: false
  blanks: []
  blank_ratio: 10.0
```
## Controls and outputs
Blanks contribute to clustering but not alpha/beta. A sample vOTU with depth below `blank_ratio` times the summed blank depth is flagged, not removed. Outputs under `cohort/diversity/`: `votu_table.tsv`, `votus.tsv`, `alpha.tsv`, conditional `beta_*.tsv`, `pcoa_bray_curtis.tsv`, `contamination.tsv`.

## Limitations
vOTUs are operational clusters, not species. Depth is semi-quantitative; multiple contigs from one genome can inflate summed depth. Short satellites may be excluded. Circular rotations and local alignment fragmentation affect clustering. Use unique contig IDs across samples, explicit negative controls, sensitivity analysis and avoid all-blank cohorts. Rerun GenBank after cohort analysis if blank flags are needed.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/diversity.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[SciPy spatial distance methods](https://docs.scipy.org/doc/scipy/reference/spatial.distance.html).
