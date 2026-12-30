# PlantVirome

**A reproducible workflow for plant virome analysis from RCA–Nanopore data.**

[Documentation](https://etibiri.github.io/PlantVirome/) · [Installation](https://etibiri.github.io/PlantVirome/getting-started/installation/) · [PyPI](https://pypi.org/project/plantvirome/) · [Changes](https://github.com/etibiri/PlantVirome/blob/main/CHANGELOG.md) · [Issues](https://github.com/etibiri/PlantVirome/issues)

PlantVirome is a command-line workflow for plant virome research. It brings sample-level results, configuration and execution records together so that researchers can trace a result back to the inputs and software used to produce it.

## What the software records

- **Provenance.** Step records include commands and file fingerprints to help explain differences between runs.
- **Completion state.** Steps using the transactional cache distinguish completed outputs from interrupted attempts.
- **Run context.** Configuration and dependency diagnostics help document the computing environment.

## Find the right guide

| I want to… | Read |
| --- | --- |
| Check platform and software requirements | [Requirements](https://etibiri.github.io/PlantVirome/getting-started/requirements/) |
| Understand the project layout | [User guide](https://etibiri.github.io/PlantVirome/user-guide/overview/) |
| Interpret a report | [Reports](https://etibiri.github.io/PlantVirome/user-guide/reports/) and [output formats](https://etibiri.github.io/PlantVirome/reference/output-formats/) |
| Audit an analysis | [Provenance](https://etibiri.github.io/PlantVirome/reference/provenance/) |
| Understand the evidence | [Validation and limitations](https://etibiri.github.io/PlantVirome/project/evidence/) |
| Check what changed in 0.1.3 | [Upgrade notes](https://etibiri.github.io/PlantVirome/project/upgrade/) |

## Check your installation

PlantVirome requires Python 3.10 or newer. The Python distribution and external executables have separate requirements. See the [installation guide](https://etibiri.github.io/PlantVirome/getting-started/installation/) for the available environments.

```console
plantvirome version
plantvirome --help
```

When reporting a problem, include the installed version, operating system, expected behaviour and a short, anonymized error message. Remove credentials, private file paths and unpublished sample identifiers.

## Interpretation

Rolling circle amplification (RCA) enriches a subset of molecules in a sample. Read counts reflect that enrichment and the sequencing process. They do not directly measure the original viral load. A completed workflow establishes software execution, not diagnostic accuracy.

## Citation and license

Cite **PlantVirome** (Ezechiel Bionimian Tibiri, Merveille Koissi Savi, Christine Tranchant-Dubreuil, and Fidèle Tiendrébéogo) and specify the version used in your study. Include the full commit for an untagged build. See the [citation guide](https://etibiri.github.io/PlantVirome/project/citation/) and [CITATION.cff](https://github.com/etibiri/PlantVirome/blob/main/CITATION.cff).

[Ezechiel Bionimian Tibiri’s ORCID](https://orcid.org/0000-0002-0417-1961) · [MIT license](https://github.com/etibiri/PlantVirome/blob/main/LICENSE) · [Contributing](https://etibiri.github.io/PlantVirome/project/support/)
