# Batch processing

The local `run` command accepts one sample at a time. Use a shell loop or a workflow manager to orchestrate multiple samples; use `submit` for Slurm. The example below reads a user-maintained tab-separated manifest with a header (`sample`, `reads_dir`, `role`), as described in [Project organization](project-organization.md).

```bash
#!/usr/bin/env bash
set -euo pipefail
mkdir -p logs
plantvirome validate-config config.yaml
while IFS=$'\t' read -r sample reads_dir role; do
  [[ -n "$sample" && -n "$reads_dir" ]] || exit 1
  [[ "$sample" =~ ^[A-Za-z0-9_-]+$ ]] || exit 1
  plantvirome run --config config.yaml --outdir results \
    --sample "$sample" --reads "$reads_dir" --threads 8 \
    --steps qc,hostdeplete,rca,assemble,classify,species,satellite,abundance \
    2>&1 | tee "logs/${sample}.log"
done < <(tail -n +2 samples.tsv)
```

Save as `run-batch.sh` and execute with Bash. This sequential workflow stops on failure; it does not silently omit unsuccessful samples. Use a dedicated results root for the cohort. Avoid unbounded parallelism: total concurrent CPU, memory and disk use scale with the number of active samples.

## Cohort diversity

Set negative control sample IDs before the run:

```yaml
diversity:
  blanks: [BLANK01]
  blank_ratio: 10.0
  exclude_unclassified: true
```

These are configurable analytical choices, not a validated universal contaminant-removal rule. Excluding unclassified sequences may remove novel viruses. Blank-associated signals require investigation, not automatic biological rejection.

```bash
plantvirome diversity --config config.yaml --outdir results \
  --sample S01 --sample S02 --sample BLANK01
for sample in S01 S02 BLANK01; do
  plantvirome genbank --config config.yaml --outdir results --sample "$sample" --force
done
plantvirome report --outdir results
```

GenBank reads cohort contamination results if available, hence the explicit ordering. A single-sample run does not automatically create a cohort. If no contigs are detected, diversity may fail; retain that result and investigate rather than fabricating a diversity table. Beta diversity requires sufficient samples with detections. RCA-derived abundance and vOTUs are operational measures and depend on thresholds, sample processing and database coverage.
