# Changelog

All notable changes to PlantVirome will be documented in this file.

The format is based on Keep a Changelog, and this project follows Semantic Versioning.

## [Unreleased] — 0.1.3

### Release highlights

PlantVirome 0.1.3 records the commands and file fingerprints behind each step.
When a run stops early, the transactional cache separates incomplete outputs
from completed results. The new diagnostics help identify configuration and
dependency problems before a run starts.

### Upgrading from 0.1.2

- Existing scripts can continue to use `plantvirome version`.
- Cached `species` results are recomputed once after the upgrade.
- `assemble/contigs.tsv` includes a new `multi_tandem` column. Readers that
  expect a fixed number of columns may need an update.
- Medaka remains optional.

### Validation and limitations

The [candidate test run](https://github.com/etibiri/PlantVirome/actions/runs/52420799562)
at commit `35dcf64` recorded 1,126 passes and two skips. The skipped tests
covered Medaka polishing and the real-data dual-origin comparison. This run
does not establish performance on a production Slurm cluster or validate
the distributions uploaded to PyPI.

### Citation

Use [CITATION.cff](CITATION.cff) to cite the software. For an untagged
build, include the full commit identifier.

### Added

- Machine-readable software citation in `CITATION.cff`, including the author’s ORCID.
- Standard `--version` and `-V` command-line options.
- Automated tests for package version consistency.
- Automated tests for CLI version commands.
- `plantvirome polish CONTIGS READS --model MODEL`: polish any FASTA with Medaka, outside `assemble`. Sequences are treated as circular and padded so the junction is polished too; `--linear` runs Medaka on them unchanged. Writes `polished.fasta` and `polish.tsv`. Medaka stays an optional install: `pip install "plantvirome[medaka]"` (it pulls PyTorch; `bgzip` and `tabix` must be on the `PATH`). Without it the command stops with a message naming the extra.
- `plantvirome deletions READS --refs REFS`: finds deleted (defective) molecules of circular genomes from split read alignments and writes `deletions.tsv` (`ref`, `ref_len`, `end`, `start`, `deleted_bp`, `reads`, `junctions`, `read_fraction`). A concatemer read counts once per read however many laps it makes.
- `assemble/contigs.tsv` has a `multi_tandem` column: `True` for a Flye contig in which TideHunter finds several tandem regions (a mosaic of concatemers, not a single genome). Such contigs are left uncollapsed, as before; they are now flagged.

### Changed

- GitHub Actions now records pytest logs, test durations and JUnit results for troubleshooting.
- The cache key of `species`, `satellite`, `abundance` and `variety` no longer includes the thread count: their results do not depend on it, so `submit` (per-step threads) and `run` (global threads) share one cache. Other steps keep threads in their key. Cached `species` results are recomputed once.
- Steps served from the cache (qc, hostdeplete, rca, assemble, classify, species) now log `<step> skipped (done)`, like the other steps; they were silent.
- `diversity` now logs which samples without any vOTU are left out of beta diversity and PCoA.
- Updated command-line help messages.
- Pinned candidate bioinformatics dependency versions to improve reproducibility.

### Fixed

- `satellite` now uses the transactional cache: a change of a group (threshold, window, reference file content, group order) or of the contigs recomputes it, and adding groups after a run without groups no longer answers `skipped (done)`. Its per-group temporary files are written to a scratch directory. Satellite results written by earlier versions are recomputed once.
- `variety` now uses the transactional cache: a change of its configuration, of the QC reads or of the variety references recomputes it, and adding references after a run without references no longer answers `skipped (done)`. Variety results written by earlier versions are recomputed once.
- `abundance` now uses the transactional cache: a change of its configuration or of its inputs (contigs, non-host reads) recomputes it, where the `.done` marker alone used to serve a stale result silently. Abundance results written by earlier versions are recomputed once.
- `diversity` and `genbank` no longer serve stale results when an upstream file they read (contigs, abundance, taxonomy, satellites, contamination) or their own configuration section changes; completion is now bound to a digest of those inputs, not only to the Species table. Results written by earlier versions are recomputed once.
- Honor CLI thread overrides in GenBank processing and reject non-positive CLI thread counts.
- Reject out-of-range numeric configuration values and inconsistent ranges.
- Preserve satellite screening without a species threshold under stricter validation.
- Reject non-mapping YAML documents rather than silently replacing falsey values with defaults.
- Recognise the Slurm `slurm X.Y.Z` banner in `plantvirome doctor`, so `sbatch` no longer reports an inconclusive version probe.
- Build the host-depletion panel from decompressed references: a gzip genome no longer silently drops the references listed after it (e.g. the chloroplast), and a missing final newline no longer glues FASTA headers.
- `classify` assigns the last common ancestor through explicit query identifiers instead of positions, so hits without a taxon identifier can no longer cause a silent taxonomic misassignment; homology statistics are kept for unresolved taxonomy and lineage responses are validated.
- `species` rejects PAF alignments with inconsistent counts or spans.
- Contig identities stay specific to their sample across samples; vOTU representatives are deterministic; contamination provenance is kept; duplicate GenBank identifiers are prevented, invalid reference origins are rejected and feature-table qualifiers are normalised.

### Security

- Slurm sample identifiers and directives are validated, and GenBank output fields are sanitised.
- `urlopen` calls have timeouts, staging files are written safely, and the download script uses HTTPS.

### Added (transactional execution)

- A shared transactional cache runs `qc`, `hostdeplete`, `rca`, `assemble`, `classify` and `species` (and, since the entries under Fixed, `satellite`, `variety` and `abundance`): outputs are published only once complete, an interrupted attempt is detected and its outputs are quarantined, and a change of configuration, inputs or required resources recomputes the step and the steps that read its outputs, not the others.
- `species` records pending and committed publication states; `genbank`, `diversity` and `report` check the Species table under the execution lock, and cache symlinks are rejected.
- `classify` validates its resources before running.

### Added (analysis provenance)

- Versioned per-step provenance, command records, file fingerprints and read-only provenance CLI.

### Added (environment diagnostics)

- Add `plantvirome doctor` with conditional dependency checks, JSON output and strict mode.

### Added (configuration preflight)

- Optional `validate-config --check-paths` and `--steps` checks for input paths and required database keys.

## [0.1.2] — 2026-12-09

### Added

- Material for MkDocs documentation framework.
- PlantVirome visual identity, including logo and favicon.
- Custom documentation stylesheet.
- Responsive documentation homepage.
- Pipeline overview documentation.

### Changed

- Updated Flye dependency to version 2.9.7.
- Updated author metadata and contact information.
- Centralized runtime version management using Python package metadata.
- Updated the sweet potato validation dataset to reference BioProject PRJNA1460897.
- Added support for Flye assembly using reads with viral protein hits.

## [0.1.1]

- Previous release.

## [0.1.0]

- Initial tagged release.

[Unreleased]: https://github.com/etibiri/PlantVirome/compare/v0.1.2...release/v0.1.3
[0.1.2]: https://github.com/etibiri/PlantVirome/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/etibiri/PlantVirome/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/etibiri/PlantVirome/releases/tag/v0.1.0
