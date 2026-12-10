# Running PlantVirome

## Local single-sample run

```bash
plantvirome validate-config config.yaml
mkdir -p logs
set -o pipefail
plantvirome run --config config.yaml --outdir results \
  --sample S01 --reads reads/S01/ --threads 8 2>&1 | tee logs/S01.log
```

`run` executes the per-sample steps in implementation order. `diversity` is excluded by default; optional reference-dependent steps may skip. `report` and `annotate` are separate commands. Check the exit status and the outputs before proceeding.

## Run selected steps

```bash
plantvirome run --config config.yaml --outdir results --sample S01 \
  --reads reads/S01/ --steps qc,hostdeplete,rca,assemble --threads 8
plantvirome run --config config.yaml --outdir results --sample S01 \
  --steps classify,species,satellite,abundance,genbank --threads 8
```

Steps are sorted according to the configured pipeline order; listing a step does not automatically schedule missing prerequisites. For example, `assemble` in units mode requires `rca/units.fasta`. Abundance and polishing use host-depleted reads even when Flye assembles raw or QC reads.

## Resume and recompute

Re-run the same command with identical inputs and config to resume: completed steps normally use `.done` markers. A changed configuration does not automatically invalidate markers. Prefer a fresh output root for parameter comparisons. To intentionally recompute a selected step and its downstream dependents:

```bash
plantvirome run --config config.yaml --outdir results --sample S01 \
  --steps assemble,classify,species,satellite,abundance,genbank --force
```

Ensure prerequisites remain compatible; recompute QC and RCA too if their parameters changed. Recompute cohort diversity separately after changing any included sample. Where optional steps are disabled, old output files can remain; a fresh output root is safer than forcing over old data.

## Cohort and report

```bash
plantvirome diversity --config config.yaml --outdir results --sample S01 --sample S02
plantvirome report --outdir results
```

Run this only when both samples have completed abundance analysis. If cohort contamination information is required in GenBank triage, regenerate GenBank outputs after diversity (see [Batch processing](batch-processing.md)).

For available flags use `plantvirome run --help`. The development branch supports `plantvirome --version` and `-V`; use `plantvirome version` for stable 0.1.2.
