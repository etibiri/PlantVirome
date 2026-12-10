# Input data

## Accepted input

PlantVirome starts from basecalled FASTQ or gzip-compressed FASTQ. Pass one or more files or directories with repeated `--reads` options to `qc` or `run`. Directory discovery is not a recursive search of a sequencing run: give the actual per-barcode directory. POD5, FAST5, BAM and sequencing summary files are not direct inputs. Perform basecalling and demultiplexing upstream, using appropriate models and kit settings.

```bash
plantvirome qc --config config.yaml --outdir results --sample S01 \
    --reads reads/S01/part01.fastq.gz --reads reads/S01/part02.fastq.gz
```

Without `--reads`, QC uses files under `results/S01/input/`. Never combine unrelated barcodes in one sample. Keep read identifiers unique within each sample and retain the original FASTQ files.

## Preflight

```bash
find reads/S01 -maxdepth 1 -type f -name '*.fastq.gz' -print
find reads/S01 -maxdepth 1 -type f -name '*.fastq.gz' -exec gzip -t {} \;
```

A successful gzip check establishes compression integrity, not biological quality or FASTQ validity. Record basecaller version, model, sequencing chemistry, library preparation, barcode, extraction batch, RCA protocol and negative controls. Inspect read length distributions, not only mean quality: long tandem reads are informative for unit consensus.

## Quality control decisions

```yaml
qc:
  min_length: 200
  min_quality: 10
  max_length: null
  trim_adapters: false
```

Set `trim_adapters: false` only when upstream trimming is appropriate and confirmed. Otherwise use the default `true` (Porechop_ABI). Internal adapter splitting is disabled by design. Chopper performs length and quality filtering. Avoid an arbitrary low maximum read length, which can remove RCA concatemers. Thresholds are starting points, not universal quality standards.

Inspect `qc/stats.json` and `qc/reads.qc.fastq.gz`. When comparing `flye_reads: raw` with other modes, configure raw retention before QC; see [Assembly strategies](assembly-strategies.md).

!!! warning "Controls and interpretation"
    Include extraction and amplification blanks and, where feasible, a positive control. Index leakage, template switching and amplification bias can create misleading sequence evidence. A negative result is not proof of absence.
