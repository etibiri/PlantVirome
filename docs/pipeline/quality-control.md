# Read quality control

## Scientific rationale
RCA concatemers encode multiple copies of a template. Excessive length filtering destroys that redundancy. Input is basecalled FASTQ (plain or gzip), not raw electrical signal.

## Algorithm and mathematics
The Phred definition is $Q=-10\log_{10}p_e$. A Q10 base has nominal error probability 0.1; a read quality threshold is not a guarantee of per-base accuracy. PlantVirome delegates quality filtering to Chopper rather than recomputing read quality itself.

Porechop_ABI runs with `-abi --no_split` if trimming is enabled. Internal adapter splitting is disabled to avoid fragmenting concatemers. Chopper applies length and quality thresholds. For sorted read lengths $l_1\geq\cdots\geq l_n$, N50 is $l_k$ at the first $k$ where $\sum_{i=1}^k l_i\geq\frac12\sum_i l_i$. This is a base-weighted statistic, not median read length.

## Configuration
```yaml
qc:
  min_length: 200
  max_length: null
  min_quality: 10.0
  trim_adapters: true
```
## Inputs and outputs
FASTQ files/directories; `qc/reads.qc.fastq.gz`, `qc/stats.json` (raw and filtered counts, bases, N50, mean and maximum). `qc/raw.fastq.gz` is retained only for Flye raw mode configured before QC.

## Interpretation and limitations
Compare retained reads and bases, not just N50. Already trimmed reads may use `trim_adapters: false`. Read IDs should be unique; input must use ordinary four-line FASTQ records. QC cannot establish viral origin or correct amplification bias. Keep original FASTQ and basecalling metadata.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/qc.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[Chopper](https://github.com/wdecoster/chopper) · [Porechop_ABI](https://github.com/bonsai-team/Porechop_ABI)
