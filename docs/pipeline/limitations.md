# Scientific limitations and validation priorities

## Scope of inference
RCA preferentially amplifies circular DNA; the absence of a recovered genome is not evidence of absence of infection. Amplification, extraction, library preparation, basecalling, host filtering, assembly, database composition and thresholds all affect recovery. RNA viruses require an appropriate upstream protocol and cannot be assumed represented.

| Claim | Required additional evidence |
|---|---|
| Complete circular genome | junction-spanning reads, architecture, independent validation |
| Novel species | complete genomes, formal group-specific identity and taxonomy |
| Mixed infection | distinct supported genomes, controls against cross-contamination |
| Cognate DNA-A/DNA-B | linkage or biological evidence beyond co-detection |
| Helper–satellite association | experimental or independent functional evidence |
| Recombination | dedicated breakpoint analysis and exclusion of RCA artifacts |
| Viral load | calibrated independent quantification |
| Cultivar identity | validated marker panel and independent genotyping |

## Implementation caveats
Local alignment span sums in species, abundance and diversity can double-count overlaps. Greedy seed clustering and connected-component clustering can merge close variants. The circularity flag is heuristic. Protein-only preselection may remove noncoding satellites. Completion markers do not fingerprint input or configuration; use new output directories when parameters change. Report exact versions, database provenance, read selection, parameters and negative controls.

## Validation plan
Use synthetic mixtures with known genome truth, distinct strains and satellites; vary read length, error profile, abundance and chimera fraction. Report sequence identity, completeness, false positives, per-genome recall, assembly errors, runtime and peak memory. Compare units and all four Flye read selections on identical samples. Treat biological samples without ground truth as observational validation. The 0.1.2 release test log reported 74 passed and one optional Medaka test skipped; this is software evidence, not a sensitivity/specificity estimate or a validation of the development snapshot.

## Implementation reference

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
