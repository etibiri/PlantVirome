# Quick start: your first RCA–Nanopore sample

This walkthrough uses one sample and the virus-agnostic default configuration. It requires a real basecalled FASTQ input and a working installation; it does not ship example reads or promise a particular viral detection result.

## 1. Prepare the project

```bash
mkdir -p plantvirome-analysis/fastq/s1
cd plantvirome-analysis
```

Place your demultiplexed FASTQ or FASTQ.gz files inside `fastq/s1/`. Run all following commands from this analysis directory.

```text
plantvirome-analysis/
└── fastq/
    └── s1/
        └── reads.fastq.gz
```

## 2. Prepare databases and configuration

```bash
plantvirome download-db --outdir db/refseq_viral --threads 4
cp "$(plantvirome presets)/default.yaml" config.yaml
```

Edit `config.yaml` to contain:

```yaml
threads: 4
host:
  name: unspecified
  references: []
  variety_references: []
databases:
  viral_protein: db/refseq_viral/viral_protein.dmnd
  taxdump: db/refseq_viral/taxdump
qc:
  min_length: 200
  min_quality: 10
```

Replace the host name and add an appropriate host FASTA if available. With the empty reference list shown here, host depletion passes all QC reads through. This is suitable for testing the workflow but not a substitute for a curated host panel in a scientific analysis.

If adapters have already been trimmed during basecalling, consider setting `qc.trim_adapters: false`. Do not impose an unnecessarily short maximum read length: long RCA concatemers are useful signal.

```bash
plantvirome validate-config config.yaml
```

Expected response: `OK`. This checks the YAML schema, not the presence or biological suitability of every referenced file.

## 3. Run the analysis

```bash
plantvirome run \
    --config config.yaml \
    --outdir results \
    --sample s1 \
    --reads fastq/s1/ \
    --threads 4
```

The command executes sample-level steps in their configured pipeline order. Species and satellite analysis require corresponding optional references; host variety analysis also needs references. The default assembly method uses RCA unit consensuses. A sample with insufficient clean units can produce an empty assembly without a software error.

## 4. Inspect results

```bash
plantvirome report --outdir results
```

Open `results/report.html` in a browser. Inspect the individual step directories under `results/s1/` as well.

| Location relative to `results/s1/` | Purpose |
|---|---|
| `qc/reads.qc.fastq.gz` | Quality-filtered reads |
| `qc/stats.json` | Read QC statistics |
| `hostdeplete/reads.nonhost.fastq.gz` | Reads not assigned to host panel |
| `hostdeplete/reads.host.fastq.gz` | Retained host-labelled reads |
| `rca/units.flagged.fasta` | Putative problematic RCA units |
| `assemble/` | Reconstructed contigs and assembly evidence |
| `classify/`, `species/`, `satellite/` | Taxonomic evidence, when configured |
| `abundance/` | Read support, coverage and semi-quantitative abundance |
| `genbank/submission.fsa`, `genbank/features.tbl` | Candidate submission files, when generated |

Do not submit sequences automatically. Inspect contig completeness, coverage, circularity evidence, taxonomic assignments, metadata and annotation. NCBI submission validation remains a separate step.

## 5. Optional: compare assembly strategies

For a separate analysis using Flye, copy the YAML and add the following top-level section (or merge into an existing `assemble` section):

```yaml
assemble:
  method: flye
  flye_reads: nonhost
```

Use a separate output directory to avoid reusing completed steps from the earlier configuration:

```bash
plantvirome run --config config-flye.yaml --outdir results-flye \
    --sample s1 --reads fastq/s1/ --threads 4
```

The example assumes you saved the modified YAML as `config-flye.yaml`. Flye and RCA-unit assembly have different failure modes. Compare results and confirm candidate genomes independently; a larger contig count is not necessarily better.

## 6. Extend to multiple samples

Run each sample with a unique `--sample` identifier. After sample-level analyses are complete, run:

```bash
plantvirome diversity --config config.yaml --outdir results
plantvirome report --outdir results
```

Use the same configuration and database snapshot across comparable samples. For Slurm, consult `plantvirome submit --help` and first use `--dry-run` to inspect generated scripts. Completed steps are tracked using `.done` markers; changing YAML does not automatically invalidate prior outputs. Use a fresh output directory for methodological comparisons, or explicitly rerun the affected steps and all downstream dependencies.
