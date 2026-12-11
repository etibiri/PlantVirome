# Analysis provenance

DEV-03 records individual attempts at canonical pipeline steps, including standalone commands, local `run`, Python step entry points and Slurm jobs using those commands. It does not change `.done` cache validity.

```yaml
provenance:
  enabled: true
  fingerprint_mode: fast
  record_commands: true
  record_environment: true
  record_inputs: true
  record_outputs: true
  record_databases: true
```

Modes: `none` records paths and availability, `fast` adds size and nanosecond modification time, `sha256` also reads file content. Fast fingerprints are not cryptographic identities. SHA-256 may increase I/O considerably; repeated step-level hashing is not deduplicated across jobs or steps. Directory inventory does not traverse nested directory symlinks. Unreadable and missing resources are recorded explicitly.

Each attempt writes `<step>/.provenance/<attempt_id>.json` atomically at start and completion. Successful producing attempts also update `<step>/provenance.json`. Cached skips do not replace the producer record. Optional unconfigured steps are distinguished from cache skips. A failed attempt is retained separately; a previous successful record may refer to older results, and a forced failed run can leave partial outputs and an existing `.done` marker. Inspect the history, not just the latest successful record. Hard termination can leave `running` records. Concurrent attempts on the same sample/step are not supported by the pipeline; unique provenance filenames do not make output writes safe.

Records contain schema version, attempt/run IDs, UTC timestamps, effective configuration (including actual thread override), configuration SHA-256, software version, editable source commit/dirty status when available, selected Slurm identifiers, and Python metadata. Local `run` shares a run ID across steps; independently submitted Slurm jobs have separate run IDs. Input/database inventories describe candidate dependencies declared by the step, not proof of every file accessed. Output inventory records retained files, distinguishes unchanged metadata from new/changed metadata, and does not imply every retained file was produced during the attempt. Deleted intermediates are not inventoried. Command capture covers the shared runner and direct TaxonKit calls; internal commands spawned by external programs are not observed. Tool version probes are best-effort and separate from actual execution. No stdin, full environment, or subprocess output is captured by the command recorder. Paths, configuration metadata, command arguments and error messages can still contain sensitive information; inspect reports before sharing.

```bash
plantvirome provenance --outdir results --sample sample01
plantvirome provenance --outdir results --sample sample01 --step assemble --json
plantvirome provenance --outdir results --step diversity --json
```

The CLI is read-only. Exit 0: records found; 1: no records (including legacy outputs); 2: invalid request or unreadable report. With `--json`, successful/empty queries emit an array. No retroactive provenance is inferred. Do not treat these reports as proof of reproducibility without data and environment validation.
