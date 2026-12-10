# Reports

PlantVirome generates a self-contained HTML report from existing output tables. It does not run missing analysis steps or recompute evidence.

```bash
plantvirome report --outdir results
# Optional alternative filename
plantvirome report --outdir results --out results/project-report.html
```

The default report is `results/report.html`. Open it in a browser. The implementation discovers samples through `*/genbank/contigs.qc.tsv`, so samples without a completed GenBank triage may be absent even if earlier steps succeeded. The report uses available species, abundance, GenBank annotation and cohort diversity tables; absent optional tables should not be interpreted as zero biological signal.

## Review checklist

Compare the report's sample list against your manifest. Inspect submission/review/reject decisions, candidate identities, coverage and cohort results. The report is a visualization of pipeline outputs, not an independent confirmation. Inspect underlying TSVs when a displayed summary is truncated (the vOTU table display is limited to the first 50 entries). Check that negative controls are appropriately represented and that partial runs are not silently treated as complete.

## Standalone annotation

When reference proteins are available, genes can also be annotated independently of the report:

```bash
plantvirome download-proteins db/begomovirus/refs.tsv
plantvirome annotate results/S01/assemble/contigs.fasta \
  --proteins db/begomovirus/refs.faa --outdir annotation/S01 --threads 8
```

Reference homology and expected-gene checks can identify missing or truncated genes but are sensitive to reference selection and ORF prediction. Review overlapping or origin-crossing ORFs manually. The standalone annotation output is separate from the integrated GenBank report tables.

Regenerate the report after modifying or rerunning analysis steps. Archive the HTML alongside its TSVs, configuration and database provenance. Review sample metadata before sharing reports outside the project.
