# Genome polishing

## Scientific rationale
Long-read consensus can retain substitutions and indels, particularly in homopolymers. Polishing may improve consensus but can introduce errors or erase minority variants.

## Implementation
Both assembly methods optionally use host-depleted reads, randomly subsampled with the configured seed and base cap. Racon rounds use minimap2 `map-ont` alignments; optional Medaka follows and must match the basecalling model. The padding routine extends eligible sequences at both ends by $p=\min(500,\lfloor L/3\rfloor)$ bases, then attempts to recover one unit using a sequence anchor. Sequences shorter than 300 bp are not padded. A recovered sequence is accepted only if $0.95L\leq L'\leq1.05L$; otherwise the original is retained. This routine is not a topology-aware proof of circularity.

```yaml
assemble:
  polish_rounds: 2
  polish_max_bases: 50000000
  polish_medaka_model: null
```
## Outputs
`assemble/contigs.prepolish.fasta` when polishing runs; final `contigs.fasta`. Medaka is optional and its test was skipped in the 0.1.2 release validation. Missing host-depleted reads cause polishing to be skipped.

## Standalone Medaka

Medaka is an optional install (it pulls PyTorch): `pip install "plantvirome[medaka]"`, or put `medaka_consensus`, `bgzip` and `tabix` from another environment on the `PATH`. `plantvirome polish CONTIGS READS --model MODEL` polishes any FASTA with reads, outside `assemble`. Sequences are treated as circular and padded as above; `--linear` runs Medaka on them unchanged. Outputs in `--outdir` (default `polish/`): `polished.fasta` and `polish.tsv` (`contig`, `length_in`, `length_out`, `changed`). A sequence Medaka does not return stays unchanged.

## Recommended practice
Compare pre- and post-polish sequences, inspect indels in coding regions and junctions, and validate against truth sequences or orthogonal reads. More rounds do not necessarily improve accuracy. Preserve basecaller model and tool versions. Do not interpret changed bases as within-host variants without independent evidence.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/assemble.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

Vaser R. et al. (2017). Fast and accurate de novo genome assembly from long uncorrected reads. [doi:10.1101/gr.214270.116](https://doi.org/10.1101/gr.214270.116). · [Medaka](https://github.com/nanoporetech/medaka)
