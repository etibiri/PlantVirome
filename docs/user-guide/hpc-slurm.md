# HPC and Slurm

PlantVirome generates one job per sample per step and one cohort job for diversity. Jobs in a step wait for all jobs in the preceding selected step through `afterok` dependencies. This is a stage-wide barrier, not independent per-sample chains.

## Prepare the cluster

Install the environment on shared storage or ensure it is accessible on every compute node. Use shared absolute paths for references, inputs, configuration and outputs. The generated QC scripts do not include `--reads`; stage input files or symlinks under `<outdir>/<sample>/input/`.

```bash
mkdir -p results/S01/input results/S02/input
ln -s "$PWD/reads/S01/"*.fastq.gz results/S01/input/
ln -s "$PWD/reads/S02/"*.fastq.gz results/S02/input/
```

Example resource configuration (adapt partition, Conda path, account and quotas to the cluster):

```yaml
slurm:
  partition: normal
  setup:
    - 'source "$HOME/miniforge3/etc/profile.d/conda.sh"'
    - 'conda activate plantvirome'
  default:
    cpus: 4
    mem_gb: 16
    time: '04:00:00'
  steps:
    assemble:
      cpus: 8
      mem_gb: 32
      time: '12:00:00'
    diversity:
      cpus: 8
      mem_gb: 32
      time: '08:00:00'
```

These are initial requests, not measured requirements. Most generated commands receive `--threads` equal to allocated CPUs; the GenBank implementation uses `cfg.threads` for CheckV, so ensure the top-level setting does not exceed the allocated CPUs when using CheckV.

## Dry run and submit

```bash
plantvirome submit --config config.yaml --outdir results \
  --sample S01 --sample S02 --dry-run
cat results/slurm/assemble.S01.sh
```

Check the resource requests, shell initialization, paths and command arguments. By default, submission includes the cohort step and optional per-sample steps. To omit diversity or tailor the run, supply `--steps` explicitly.

```bash
plantvirome submit --config config.yaml --outdir results \
  --sample S01 --sample S02 \
  --steps qc,hostdeplete,rca,assemble,classify,species,satellite,abundance,diversity,genbank
squeue -u "$USER"
sacct -u "$USER" --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS
```

Logs are in `results/slurm/logs/`. A failed predecessor can leave downstream jobs pending with unsatisfied dependencies. Inspect logs and scheduler state before cancelling or resubmitting specific jobs. Do not duplicate an active workflow writing to the same result directory. Completed jobs can be reused through `.done` markers only when inputs and settings are unchanged. After cohort completion, generate the report separately.
