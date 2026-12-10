# Exit status, logs and resumption

PlantVirome uses Typer for argument parsing and Python exceptions for failures. The source does not define a stable enumerated error-code taxonomy. A successful command normally returns zero; parser errors and unhandled exceptions return nonzero. Do not infer biological success from a zero exit code.

## Completion markers

Per-step `.done` files indicate that the step marked itself complete. An intentionally skipped optional step can also be marked done, and an empty assembly can be a successful result. These markers do not fingerprint input reads, parameters, tools or databases. They do not prove the current outputs correspond to the current YAML.

`--force` reruns the selected step(s); it does not automatically invalidate dependants. Use a fresh output directory for comparisons, or explicitly rerun the changed step and every affected downstream step. Cohort outputs and reports must also be refreshed when their inputs change.

## Shell logging

```bash
mkdir -p logs
set -o pipefail
plantvirome -v run --config project.yaml --outdir results --sample s1 \
  --reads reads/s1 2>&1 | tee logs/s1.log
```

Use Bash for `pipefail`; inspect the exit status immediately after the pipeline. Logs contain structured events and diagnostic messages; CLI output may be separate. Slurm writes logs under `<outdir>/slurm/logs/` and uses `afterok` dependencies between successive step groups.

## Common failures

| Symptom | Check |
|---|---|
| YAML validation exception | Unknown keys, invalid types, required fields |
| Missing input / database | Working directory, path spelling, read staging, permissions |
| Missing executable | Activated environment and PATH |
| No clean RCA units | Read lengths, repeat period window, QC and library design |
| No detected contigs in cohort | Abundance tables, breadth and minimum length filters |
| Skipped step | Configuration, existing `.done` marker |
| Slurm dependent job waiting | Previous step group status; inspect failed job logs |

Check [Troubleshooting](../user-guide/troubleshooting.md) for operational examples. Record error text and exact commands when reporting issues; never include API tokens or confidential sample metadata.
