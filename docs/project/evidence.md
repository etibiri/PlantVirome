# Validation and limitations

## What was checked for 0.1.3?

| Evidence | Observation | Scope |
| --- | --- | --- |
| [GitHub Actions run 52599139971](https://github.com/etibiri/PlantVirome/actions/runs/52599139971) | 1,126 passed, 2 skipped, 0 failures | Linux CI at [dba7a85](https://github.com/etibiri/PlantVirome/commit/dba7a855caabc04143aa686d10cec6f14e12514b) |
| Local packaging review at the same revision | Wheel and source distribution passed strict Twine checks and 14 structural checks | Package metadata and archive contents |
| Clean wheel installation | Python 3.12.16 reported 0.1.3. Package import, CLI help and dependency checks succeeded. | One local Linux environment |

These results apply to the revision shown. Rebuilt distribution files can differ. The two skipped tests do not count as passes. A successful software test suite does not establish diagnostic sensitivity, specificity or agreement across platforms.

## Historical case studies

The [archived case studies](https://github.com/etibiri/PlantVirome/blob/dba7a855caabc04143aa686d10cec6f14e12514b/README.md#validation-on-real-data) document earlier observations. Keep their original units when interpreting the results.

| Collection | What the historical record describes | Interpretation |
| --- | --- | --- |
| Sweetpotato | 66 MinION runs associated with PRJNA1460897 | A sequencing run and an independent plant are different units. |
| Yam | Observations on *Dioscorea* material | The historical observations do not establish a public dataset or its size. |
| Cassava | 96 barcodes | This count cannot be substituted for the number of biological samples in a different collection. |

The historical cases are descriptive. They provide no independent estimate of accuracy and should not be pooled into a performance score. See [scientific limitations](../pipeline/limitations.md) for interpretation and [provenance](../reference/provenance.md) for the records associated with a result.

## What remains unverified?

A generic scheduler test cannot establish end-to-end performance of the packaged application on a production cluster. Likewise, the local installation check covers one Python environment. Claims about other platforms require separate evidence.
