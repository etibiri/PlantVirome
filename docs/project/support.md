# Support and contributions

## Frequently asked questions

### Why can I import PlantVirome but still see a missing dependency?

The Python package and external executables have separate requirements. Compare the [dependency list](../reference/dependencies.md) with the [environment diagnostics](../reference/doctor.md).

### Which version does this site describe?

This edition covers 0.1.3. Some technical pages identify an earlier implementation snapshot. For questions about a specific installation, report its exact version and consult its local help.

### Where should I start if a run stopped?

Review the [exit status and logs](../reference/exit-status.md), [provenance records](../reference/provenance.md) and [troubleshooting guide](../user-guide/troubleshooting.md). Keep the original logs available for comparison.

## Report an issue

[Search existing issues](https://github.com/etibiri/PlantVirome/issues) before opening a new report. Include the version, platform, expected result, observed behaviour and a minimal example with synthetic identifiers. Remove secrets and unpublished data from attachments.

## Contribute documentation

Edit Markdown in `docs/` and register new pages in `mkdocs.yml`. From the repository root in a dedicated Python environment, check the site with the following commands.

```bash
python -m pip install -r requirements-docs.txt
python -m mkdocs build --strict
python -m mkdocs serve
```

Review the preview at the address printed by MkDocs. Check headings, navigation, links and mobile rendering before submitting a pull request.

## Project

Maintained by [Ezechiel Bionimian Tibiri](https://orcid.org/0000-0002-0417-1961). PlantVirome is distributed under the [MIT license](https://github.com/etibiri/PlantVirome/blob/main/LICENSE).
