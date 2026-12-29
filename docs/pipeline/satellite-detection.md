# Satellite DNA characterization

## Algorithm
For each configured satellite group, select contigs within its inclusive length window and align to the reference panel using the species module's PAF aggregation and selection. Reference components are overridden to A for this comparison. The best result across groups is selected by identity then query coverage. Protein taxonomy matching a satellite-related lineage provides a fallback when no usable nucleotide match is found. The whole step is skipped when no groups are configured, including the fallback.

| Call | Meaning |
|---|---|
| known_satellite | query coverage and configured identity threshold pass |
| novel_satellite_candidate | usable match but full criterion not met |
| satellite_related | usable match, no threshold configured |
| protein_only_candidate | satellite-like protein taxonomy without usable nucleotide hit |

```yaml
satellite:
  min_cover: 0.8
  min_partial_cover: 0.3
  min_ref_cover: 0.8
  borderline_margin: 0.01
  groups:
    example:
      reference: db/satellites/refs.fasta
      species_threshold: null
      min_length: 500
      max_length: 2000
```
The example is exploratory, not a universal biological length window. Configure each group separately using curated references and the applicable taxonomy.

## Outputs and limitations
`satellite/satellites.tsv` contains group, reference, identity, cover, call, caveat and protein hint. Noncoding deltasatellites may escape protein selection; short defective DNAs and RCA artifacts may resemble satellites by length. Co-occurrence does not demonstrate helper dependence. Inspect motifs, genome organization and circular read support; use independent biological evidence for functional association.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/satellite.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[ICTV reports and taxonomy](https://ictv.global/report).
