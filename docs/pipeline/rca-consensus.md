# RCA concatemer consensus

## Scientific rationale
Rolling-circle amplification can generate tandem copies of circular templates. Intra-read repeat consensus can reduce random sequencing errors, but copies are not independent molecules.

## Algorithm
TideHunter detects tandem repeats and supplies consensus sequences. PlantVirome parses its tabular output (`-f 2`) and classifies each read by the number of detected repeat regions and their span. For one region, $C=(e-s)/L$.

| Class | Decision | Destination |
|---|---|---|
| clean | one region, $C\geq0.8$ by default | `units.fasta` |
| partial | one region, lower coverage | `units.flagged.fasta` |
| multi | more than one region | `units.flagged.fasta` |
| untandem | no region | no unit |

```yaml
rca:
  min_copies: 2
  min_period: 300
  max_period: 20000
  min_read_cover: 0.8
```
## Inputs and outputs
Non-host reads; `rca/units.fasta`, `units.flagged.fasta`, `reads.tsv`, `stats.json`. The table records class, regions, copies, unit length and identity reported by TideHunter.

## Limitations and practice
Repeat period is a candidate unit length, not proof of a genome. A short read may contain a complete genome but lack repeats. Similar-template chimeras may look clean, and genuine biological rearrangements may be flagged. Tune period bounds to expected genome sizes; inspect flagged units and use an independent Flye analysis when tandem support is sparse.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/rca.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[TideHunter source and publication information](https://github.com/yangao07/TideHunter).
