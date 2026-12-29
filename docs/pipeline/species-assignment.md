# Nucleotide species assignment

## Algorithm and equations
Minimap2 `asm20 -c -N 100 -p 0.3` compares contigs with reference genomes. For each query-reference pair, aggregate alignment pieces:

$$I_{\mathrm{id}}=\frac{\sum_i m_i}{\sum_i b_i},\quad C_q^{\Sigma}=\min\!\left(1,\frac{\sum_i(q_{ei}-q_{si})}{L_q}\right),\quad C_r^{\Sigma}=\min\!\left(1,\frac{\sum_i(r_{ei}-r_{si})}{L_r}\right)$$

These are clamped interval sums (not set-union measures like $C_q^{\cup}$ in host depletion, so boundary saturation at $1$ is non-injective); overlaps can inflate coverage, assuming $\sum_i b_i > 0$ and $L_q, L_r > 0$. Select maximum identity among hits meeting query coverage, breaking ties by coverage. Otherwise select maximum query coverage then identity. No hit or coverage below `min_partial_cover` gives `no_reference_match`. Component other than A gives `other_component`; component A gives `known_species` only if full query coverage and identity pass, otherwise `novel_species_candidate`. Low reference coverage adds `partial_genome` rather than preventing a known call. Borderline and strain flags are caveats.

```yaml
species:
  species_threshold: 0.91
  strain_threshold: null
  min_cover: 0.8
  min_partial_cover: 0.3
  min_ref_cover: 0.8
  borderline_margin: 0.01
```
## Inputs and outputs
`assemble/contigs.fasta`, optional `species.reference` with headers `accession|species_name|taxid|component`; `species/species.tsv` includes nearest reference, identity, query/reference coverage, call, caveats, strand and estimated origin. No configured reference skips the step.

## Taxonomic interpretation
The 0.91 default is motivated by begomovirus DNA-A criteria, not a universal species boundary. Local PAF identity differs from global pairwise identity used by formal taxonomic methods; incomplete and divergent alignments can be misleading. Confirm candidates with curated complete genomes, appropriate circular orientation, global identity analysis and current ICTV criteria. DNA-B similarity does not establish the cognate DNA-A or reassortment.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/species.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

Brown J.K. et al. (2015). Revision of Begomovirus taxonomy based on pairwise sequence comparisons. [doi:10.1007/s00705-015-2398-y](https://doi.org/10.1007/s00705-015-2398-y). · [ICTV taxonomy](https://ictv.global/taxonomy).
