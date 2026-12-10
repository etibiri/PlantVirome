# User guide

This guide describes operational use of PlantVirome on basecalled, demultiplexed RCA–Nanopore reads. It follows the development snapshot `3975ae9` (`0.1.3.dev0`); the stable release is `0.1.2`. Check `plantvirome version` and the local subcommand help before applying examples to another release.

## Choose your workflow

| Goal | Start here |
|---|---|
| Prepare sequencing files | [Input data](input-data.md) |
| Keep an auditable analysis | [Project organization](project-organization.md) |
| Configure a host and virus group | [Configuration](configuration.md) |
| Run one sample | [Running PlantVirome](running-plantvirome.md) |
| Compare genome reconstruction methods | [Assembly strategies](assembly-strategies.md) |
| Analyze multiple samples | [Batch processing](batch-processing.md) |
| Use a compute cluster | [HPC and Slurm](hpc-slurm.md) |
| Isolate dependencies | [Containers](containers.md) |
| Interpret results | [Output files](output-files.md) and [Reports](reports.md) |
| Recover from failures | [Troubleshooting](troubleshooting.md) |

## Scientific scope

The pipeline is virus-agnostic in configuration, not an unbiased detector of all viral genomes. RCA favors amplifiable circular templates; linear molecules, RNA viruses without an appropriate preceding laboratory protocol, divergent viruses, and rare templates may be underrepresented. Read depth after amplification is not absolute viral load. A circular assembly, sequence similarity or a predicted ORF alone does not establish infectivity or a novel species.

```mermaid
graph TD
    A[Basecalled FASTQ] --> B[QC and host depletion]
    B --> C[RCA units or Flye assembly]
    C --> D[Protein classification]
    C --> E[Nucleotide species and satellite screening]
    C --> F[Read support]
    D --> G[GenBank triage]
    E --> G
    F --> G
    F --> H[Cohort diversity]
    H --> I[HTML report]
    G --> I
```

For installation and database preparation, see [Getting Started](../getting-started/overview.md). For the execution model, see the [pipeline overview](../pipeline/overview.md).
