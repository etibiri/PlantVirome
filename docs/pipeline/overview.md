# Scientific pipeline

PlantVirome orchestrates RCA-aware reconstruction and characterization of basecalled Nanopore reads. It targets RCA-amplifiable DNA, not the entire plant virome. This methodological guide describes the actual implementation rather than an idealized workflow.

```mermaid
flowchart TD
 A[FASTQ] --> B[QC]
 B --> C[Host depletion]
 C --> D[TideHunter units]
 D --> E[Unit clustering]
 A -. raw retained by QC .-> F[Flye]
 B --> F
 C --> F
 E --> G[Polishing]
 F --> H[Multimer collapse]
 H --> G
 G --> I[Protein classification]
 G --> J[Nucleotide assignment]
 G --> K[Satellite search]
 G --> L[Read support]
 C --> L
 L --> M[Cohort diversity]
 L --> N[Submission QC]
 I --> N
 J --> N
 K --> N
 M -. optional blank evidence .-> N
 B --> O[Host markers]
```

## Methodological chapters

| Stage | Chapters |
|---|---|
| Preprocessing | [Quality control](quality-control.md), [Host depletion](host-depletion.md), [RCA consensus](rca-consensus.md) |
| Reconstruction | [Assembly](assembly.md), [Circularity](circularity.md), [Polishing](polishing.md) |
| Characterization | [Classification](classification.md), [Species assignment](species-assignment.md), [Satellites](satellite-detection.md) |
| Quantification | [Abundance](abundance.md), [Chimeras](chimera-detection.md), [Diversity](diversity.md) |
| Reporting | [Host variety](host-variety.md), [Annotation](genome-annotation.md), [GenBank](genbank-submission.md) |
| Interpretation | [Limitations](limitations.md) |

The arrows represent data dependencies, not necessarily scheduling order. Flye viral selection uses the QC reads and a protein database before contig classification. Diversity is a separate cohort step; standalone annotation and report are separate commands. See the [User Guide](../user-guide/overview.md) for execution.

## Implementation reference

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.
