# Environment diagnostics

`plantvirome doctor` checks the installed environment without installing tools, downloading databases or executing a sequencing workflow.

```bash
plantvirome doctor
plantvirome doctor --config config.yaml --steps qc,hostdeplete,rca,assemble
plantvirome doctor --config config.yaml --json
plantvirome doctor --config config.yaml --strict --slurm --disk-path /projects
```

Without a configuration or explicit steps, all eight pinned baseline bioinformatics executables are required. Optional engines are not mandatory unless selected by the configuration. With a configuration, the chosen steps determine executable requirements; omitted prerequisites are not inferred. The existing `check_config_paths` checks **all configured paths**, even those not needed by the chosen steps, and mandatory database keys for selected steps. Paths remain relative to the current working directory. No config means no database checks.

| Status | Meaning |
|---|---|
| PASS | Check satisfied |
| FAIL | Mandatory dependency or configured resource missing/incompatible |
| WARN | Version probe inconclusive, pin mismatch or environment warning |
| OPTIONAL | Unrequested dependency or check |

Exit codes: 0 = no blocking failure; 1 = failure (or warning under `--strict`); 2 = invalid request/configuration. JSON includes a schema version, tool paths, versions, selected steps, system information and exit code. Version pins are reference environment versions, not proven minimum compatibility requirements. Version probes are bounded by an eight-second timeout per executable. A probe failure does not prove a tool is broken. CPU count and Linux available memory are host observations, not Slurm allocations; disk space is for `--disk-path`. No biological validity or database content integrity is guaranteed. Run on the actual execution node/environment as appropriate; `--slurm` only checks the submission executable.
