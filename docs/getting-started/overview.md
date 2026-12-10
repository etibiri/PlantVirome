# Getting started

PlantVirome is an open-source, virus-agnostic pipeline for reconstructing and characterizing plant viral genomes from rolling-circle amplification (RCA) and Nanopore sequencing data. Host references, databases and virus-specific thresholds are configured in YAML rather than embedded in the algorithms.

!!! info "Release and development versions"
    The stable release is **0.1.2**. This documentation is maintained on the **0.1.3** development branch (`0.1.3.dev0`). Commands in this guide use the `plantvirome version` subcommand, available in both versions. The global `--version` and `-V` flags are development additions.

## Choose your starting point

<div class="grid cards" markdown>

- **[Installation](installation.md)**

    Set up the Python package and external tools using Conda or containers.

- **[Requirements](requirements.md)**

    Review supported inputs, dependencies and computational resources.

- **[Databases](databases.md)**

    Build a taxonomically indexed viral protein database and optional nucleotide references.

- **[Quick start](quickstart.md)**

    Configure and run a first sample, then inspect the output.

</div>

## Scientific scope

The pipeline takes basecalled FASTQ reads and produces genome candidates, taxonomic assignments, read-support statistics, cohort-level diversity estimates and GenBank-ready submission files. It is particularly suited to circular DNA enriched by RCA, including geminiviruses and associated satellites. Other genome architectures require suitable parameters and independent validation.

```mermaid
flowchart LR
    A[Basecalled FASTQ] --> B[QC]
    B --> C[Host depletion]
    C --> D[RCA consensus]
    D --> E[Assembly and polishing]
    E --> F[Protein classification]
    F --> G[Reference-based species and satellite calls]
    G --> H[Read support]
    H --> I[GenBank preparation]
    H --> J[Cohort diversity]
```

See the [pipeline overview](../pipeline/overview.md) for the full workflow. The optional host variety analysis is separate from viral characterization; an HTML report summarizes available sample outputs.

## Interpret the results responsibly

- RCA enrichment is not an unbiased survey of all viruses. RNA viruses and non-circular templates may be underrepresented or absent.
- Protein-based lowest common ancestor (LCA) classification and reference-based nucleotide assignment are complementary; neither establishes a novel species by itself.
- Circularity and read depth are computational evidence, not proof of an infectious complete genome.
- RCA-derived relative abundance is semi-quantitative, not an absolute viral load. Multiple copies in a concatemer are not independent molecules.
- Closely related variants, template switching and host-derived sequences can complicate reconstruction. Negative controls and independent confirmation are important.
