# Project organization

Keep input, reference databases, configuration and generated outputs separate. Use stable sample identifiers without spaces or path separators. The following is a recommended project layout, not a required repository structure.

```text
project/
├── config.yaml
├── samples.tsv
├── reads/
│   ├── S01/
│   └── S02/
├── db/
│   ├── viral/
│   └── begomovirus/
├── host/
│   └── host.fa
├── logs/
└── results/
```

Run commands from the project root. YAML paths are loaded as written, not automatically relative to the YAML file. Absolute paths are recommended for Slurm; consistent relative paths work when all commands execute from the same project root. Container paths must resolve inside the container.

## Sample manifest

A manifest is a user-maintained record, not an input consumed automatically by the CLI.

```text
sample	reads_dir	role
S01	reads/S01	sample
S02	reads/S02	sample
BLANK01	reads/BLANK01	blank
```

Use a separate CSV with a `sample` column for `genbank.metadata_csv` when submission metadata vary per sample. Do not include invented collection dates or countries. Keep sample naming consistent across these records and `--sample`.

## Provenance

```bash
mkdir -p logs
plantvirome version > logs/plantvirome-version.txt
conda list --explicit > logs/conda-explicit.txt
python -m pip freeze > logs/python-packages.txt
sha256sum config.yaml > logs/config.sha256
```

Archive database `download.json`, reference accessions and checksums, input checksums, command logs and the exact configuration. Do not archive credentials. For a source installation, also record `git rev-parse HEAD` from the software repository.

For assembly comparisons use separate output roots such as `results-units` and `results-flye-viral`. A `.done` marker does not encode the configuration or input checksum; using separate roots prevents accidental reuse of stale outputs.
