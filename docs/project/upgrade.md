# Upgrading from 0.1.2

## Compatibility notes for 0.1.3

| Area | Change | Impact |
| --- | --- | --- |
| Version reporting | The CLI accepts `--version` and `-V`. | Existing scripts can continue using `plantvirome version`. |
| Cache | Earlier cached `species` results are recomputed once after the upgrade. | Allow for a longer first run. |
| Tabular output | The contig table includes a new `multi_tandem` column. | Software that assumes a fixed column count may require an update. Read fields by header name. |
| Optional dependencies | Medaka remains optional. | The base package does not include the optional extra. |

## Comparing work across versions

Keep the software version, source revision, configuration and environment record alongside each report. A version number alone cannot distinguish two untagged builds. Keep earlier evidence intact when comparing reports.

[Full changelog](https://github.com/etibiri/PlantVirome/blob/main/CHANGELOG.md) · [Release evidence](evidence.md) · [Citation](citation.md)
