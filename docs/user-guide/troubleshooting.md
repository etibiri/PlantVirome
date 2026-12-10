# Troubleshooting

Start with the exact command, version, configuration, first error message and step log. Avoid changing multiple parameters simultaneously.

| Symptom | Likely cause or diagnostic | Action |
|---|---|---|
| `plantvirome: command not found` | Wrong environment | Activate environment; inspect `command -v plantvirome` |
| Unexpected Python packages | User-site leakage | Set `PYTHONNOUSERSITE=1`; reactivate; run `python -m pip check` |
| Missing external tool | Python package alone installed | Install tools from the documented environment |
| No FASTQ files found | Wrong directory or nesting | Pass actual per-barcode FASTQ directory or repeated `--reads` |
| Invalid YAML / unknown key | Schema mismatch | Run `validate-config`; compare to packaged presets |
| No host reference | Empty host panel | Configure correct FASTA or document intentional pass-through |
| Empty unit assembly | Too few clean RCA units | Inspect `rca/stats.json`; check read lengths and repeat window; compare Flye |
| Raw reads not found | Raw retention not enabled during QC | Set `flye_reads: raw` before QC and rerun in a fresh root |
| DIAMOND hits lack taxids | Database lacks taxonomy mapping | Rebuild using `download-db` |
| Species or satellite skipped | Optional reference not configured | Prepare references and configure relevant section |
| No detected contigs in cohort | No eligible detected contigs | Review individual abundance and assembly outputs |
| Unexpected stale output | `.done` marker reused | New output root or recompute all affected steps |
| Slurm pending / dependency | Failed preceding stage or resource wait | Inspect `squeue`, `sacct` and logs |
| HTML report omits sample | GenBank triage not completed | Inspect sample `genbank/contigs.qc.tsv` |

## Environment diagnostics

```bash
plantvirome version
python -m site
python -m pip check
for tool in minimap2 chopper porechop_abi TideHunter flye racon diamond taxonkit; do
  command -v "$tool" || printf 'MISSING: %s\n' "$tool"
done
```

On Conda, use `conda env config vars set PYTHONNOUSERSITE=1`, then deactivate and reactivate. Do not install unrelated packages merely to satisfy conflicts from the user site. Check tool version and actual path, especially if a system-wide executable shadows the environment.

## Recovery

For resource errors inspect peak RSS, disk capacity and job limits. Flye can be costly on redundant RCA reads; adjust the base budget with awareness of rare-virus loss. For polishing problems inspect pre-polish sequences and read support; Medaka is optional and needs a matching model. Use a new output directory for changed hypotheses, not destructive deletion of original inputs.

When reporting a bug, provide version/commit, OS, tool versions, minimal reproducible input where permitted, sanitized YAML, relevant logs and expected versus observed behavior. Do not share credentials or confidential sample data. Report issues via the [project tracker](https://github.com/etibiri/PlantVirome/issues).
