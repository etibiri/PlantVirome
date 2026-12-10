# Dependencies

The development branch declares Python >=3.10 and uses Python 3.12 in `environment.yml`. The 0.1.2 release was tested on Linux x86_64 with Python 3.12.16 (74 passed, one optional Medaka test skipped). This is not a validation of every platform or version combination.

## Python package metadata

| Package | Declared minimum |
|---|---|
| typer | 0.12 |
| pydantic | 2.5 |
| pyyaml | 6 |
| numpy | 1.26 |
| scipy | 1.11 |
| pyrodigal-gv | 0.3 |
| pytest (dev extra) | 8 |

Setuptools >=68 is the declared build backend requirement. `pip install plantvirome` does not install external executables.

## External environment pins (development)

| Conda package | Version | Executable / use |
|---|---|---|
| chopper | 0.15.0 | chopper, QC |
| porechop_abi | 0.5.1 | porechop_abi, optional trimming |
| minimap2 | 2.31 | minimap2, alignments |
| tidehunter | 1.5.6 | TideHunter, RCA and multimer resolution |
| flye | 2.9.7 | flye, optional Flye method |
| racon | 1.5.0 | racon, polishing |
| diamond | 2.2.9 | diamond, databases, classification, viral read selection and annotation |
| taxonkit | 0.20.0 | taxonkit, taxonomy |

Optional tools not pinned in this environment: Medaka (`medaka_consensus`, with bgzip/tabix as applicable), CheckV (`checkv` plus database), Slurm (`sbatch`), and NCBI submission validation tools (manual use). Docker and Apptainer are alternative execution environments. Database downloads require network access; local analysis can use prepared references.

```bash
python -m pip check
plantvirome version
for exe in chopper porechop_abi minimap2 TideHunter flye racon diamond taxonkit; do
    command -v "$exe" || printf 'Missing: %s\n' "$exe"
done
```

The environment includes `PYTHONNOUSERSITE: "1"`. Preserve `conda list --explicit`, `pip freeze`, tool versions, and the database provenance for each analysis. Pins are not a full cross-platform lockfile. See [Installation](../getting-started/installation.md).
