# Algorithm and implementation map

The Python orchestration and decision rules are distinct from external algorithms. The paths below are relative to `src/plantvirome/steps/`. Consult the [source repository](https://github.com/etibiri/PlantVirome) at the revision used for analysis.

| Stage | Module | External method | PlantVirome logic |
|---|---|---|---|
| QC | qc.py | Porechop_ABI, Chopper | Concatenate reads, length statistics, retention |
| Host depletion | hostdeplete.py | minimap2 map-ont | Union of query intervals, soft split |
| RCA | rca.py | TideHunter | Region class and clean-unit selection |
| Units assembly | assemble.py | minimap2 | Seed clustering, doubled seed, consensus vote |
| Flye assembly | assemble.py | Flye, optional DIAMOND, TideHunter | Read selection, subsampling, multimer collapse, depth filter |
| Polishing | assemble.py | Racon, optional Medaka | End padding and anchor trimming, length guard |
| Classification | classify.py | DIAMOND blastx, TaxonKit | Near-best-hit LCA and protein identity tiers |
| Species | species.py | minimap2 asm20 | Aggregated identity, coverage and component-aware call |
| Satellite | satellite.py | minimap2 asm20 | Group size windows, reference calls, protein hints |
| Abundance | abundance.py | minimap2 map-ont | Best-contig assignment, interval depth, pair flags |
| Diversity | diversity.py | minimap2, NumPy, SciPy | Union-find, depth table, alpha, beta, PCoA |
| Host variety | variety.py | minimap2 | SNV pileup and marker coverage |
| Annotation | annotate.py, genbank.py | DIAMOND blastp, pyrodigal-gv | ORF matching, expected gene set, QC |
| Submission | genbank.py | optional CheckV | Triage, rotation, metadata and feature table |
| Report | report.py | Python | HTML summary of existing results |

See the [Scientific Pipeline](../pipeline/overview.md) for formulas and caveats. In particular, summed PAF segment lengths are not an interval union; local nucleotide identity is not global taxonomic identity; connected-component clusters can chain; RCA read depth is not absolute concentration. These are documented limitations, not features corrected by this reference kit.
