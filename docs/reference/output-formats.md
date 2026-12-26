# Output formats

Paths below are relative to `<outdir>/<sample>/` unless explicitly marked cohort or database. TSV tables have headers and tab separators; optional steps may produce no table. Do not treat missing rows as zero abundance without checking completion and configuration.

## Per-sample files

| Path | Contents |
|---|---|
| `qc/reads.qc.fastq.gz` | Filtered basecalled reads |
| `qc/raw.fastq.gz` | Retained only for Flye raw mode |
| `qc/stats.json` | `raw` and `filtered`, each with reads, bases, n50, mean, max |
| `hostdeplete/reads.host.fastq.gz` | Host-classified reads |
| `hostdeplete/reads.nonhost.fastq.gz` | Remaining reads |
| `hostdeplete/stats.json` | host, nonhost, host_fraction |
| `rca/units.fasta` | Clean consensus units |
| `rca/units.flagged.fasta` | Units from multi/partial reads |
| `rca/stats.json` | clean, multi, partial, untandem counts |
| `assemble/contigs.fasta` | Final contigs |
| `assemble/contigs.prepolish.fasta` | Pre-polishing contigs, when polishing occurs |
| `genbank/submission.fsa` | Candidate submission sequences |
| `genbank/features.tbl` | NCBI-style feature table |
| `genbank/orfs.faa` | Predicted proteins for submitted candidates |
| `variety/consensus.fasta` | Marker consensus; N at low depth |

## Per-sample TSV column dictionary

### `rca/reads.tsv`

| Column | Meaning |
|---|---|
| read | FASTQ identifier |
| class | clean, multi, partial, untandem |
| regions | Number of detected repeat regions |
| copies | Repeat copy estimates (comma-separated per region) |
| unit_length | Repeat unit lengths in bp |
| identity | TideHunter repeat identity values |

### `assemble/contigs.tsv`

| Column | Meaning |
|---|---|
| contig | Sequence identifier |
| length | Final sequence length in bp |
| coverage | Unit cluster size or Flye-reported coverage, method dependent |
| circular | Boolean circularity flag, not experimental proof |
| circ_support | Unit count or Flye multimer copy support; not comparable across methods |
| multi_tandem | `True` for a Flye contig holding several tandem-repeat regions (a mosaic of concatemers, left uncollapsed); not a single genome |

### `classify/taxonomy.tsv`

| Column | Meaning |
|---|---|
| contig, length | Identifier and bp |
| taxid, name, rank, lineage | NCBI LCA assignment |
| best_pident | Best protein hit percentage identity |
| query_cover | Fraction of contig covered by all retained search hits |
| evalue | Best-hit E-value |
| tier | close, related, distant, unclassified |

### `species/species.tsv`

| Column | Meaning |
|---|---|
| contig, length | Identifier and bp |
| best_ref, species, taxid, component | Best reference accession and metadata |
| identity | Aggregated nucleotide alignment identity, fraction |
| cover | Query coverage fraction, capped at one |
| call | known_species, novel_species_candidate, other_component, no_reference_match |
| caveat | Comma-separated flags, e.g. partial_genome, partial_alignment, borderline, new_strain |
| ref_strand, ref_origin | Reference-relative orientation and zero-based rotation offset |
| ref_length, ref_cover | Reference length and coverage fraction |

Identity is not a global ICTV pairwise identity estimate. Blank reference coordinates can indicate no usable match.

### `satellite/satellites.tsv`

Fields: `contig`, `length`, `group`, `best_ref`, `species`, `taxid`, `identity`, `cover`, `call`, `caveat`, `ref_strand`, `ref_origin`, `ref_length`, `ref_cover`, `protein_hint`. Identity and coverage are fractions. Calls are `known_satellite`, `novel_satellite_candidate`, `satellite_related`, `protein_only_candidate`. No row does not prove absence.

### `abundance/abundance.tsv`

| Column | Meaning |
|---|---|
| contig, length | Identifier and bp |
| reads | Number of reads assigned to the contig |
| mean_depth | Mean target interval coverage depth |
| depth_cv | Population standard deviation / mean depth (zero if mean zero) |
| breadth | Fraction of positions with depth > 0 |
| detected | Boolean breadth threshold decision |
| rel_abundance | Mean depth normalized over detected contigs only; fraction |
| chimeric_reads | Sum of pairwise chimera counts incident to this contig, not necessarily unique reads |

`abundance/chimeras.tsv` contains `contig_a`, `contig_b`, `reads`: counts of candidate reads for each pair. RCA depth is semi-quantitative, not absolute viral load.

### `genbank/contigs.qc.tsv`

Fields: `contig`, `seqid`, `length`, `circular`, `n_fraction`, `mean_depth`, `tier`, `organism`, `status`, `orfs`, `reasons`, `checkv_quality`, `checkv_completeness`, `checkv_contamination`, `ref_proteins`. Status is `submit`, `review`, or `reject`; `submit` is an internal eligibility decision, not NCBI acceptance. Optional CheckV fields depend on configuration.

`genbank/annotation.tsv`: `seqid`, `orf`, `begin`, `end`, `strand`, `aa`, `product`, `identity`. Coordinates are one-based, inclusive nucleotide coordinates on the reported oriented sequence; aa is protein length, identity is percent when available.

### Host markers

`variety/coverage.tsv`: `reference`, `length`, `mean_depth`, `breadth_1x`, `breadth_min_depth`, `variants`, `coverage` (OK/PARTIAL). Breadth values are fractions.

`variety/variants.tsv`: `reference`, `pos` (one-based), `ref`, `alt`, `depth`, `alt_reads`, `alt_frac`. SNVs only.

## Cohort files

Relative to `<outdir>/cohort/diversity/`:

| File | Columns / interpretation |
|---|---|
| `votu_table.tsv` | votu, representative, length, contigs, taxon, tier, lineage, one mean-depth-sum column per sample |
| `votus.tsv` | contig, votu, sample |
| `alpha.tsv` | sample, observed, shannon, simpson, pielou, chao1_reads; excludes configured blanks |
| `beta_bray_curtis.tsv` | Sample-labelled square distance matrix |
| `beta_jaccard.tsv` | Sample-labelled presence/absence distance matrix |
| `beta_aitchison.tsv` | Sample-labelled CLR Euclidean distance matrix |
| `pcoa_bray_curtis.tsv` | sample and PC columns with explained fractions in header; requires at least three nonempty nonblank samples |
| `contamination.tsv` | contig, sample, votu, contig_depth, votu_blank_depth, depth_ratio, flag; only when blanks present |

Beta matrices require at least two nonempty nonblank samples. `NA` can occur for undefined evenness. vOTUs are operational clusters, not species.

## Database and standalone outputs

`download-db` produces `viral_protein.dmnd`, `taxdump/` and `download.json` (date, base_url, taxdump_url, parts). `download-refs` writes `refs.fasta`, `refs.tsv` (accession, species, taxid, component, length, title), `refs.faa`, and `download.json` (date, taxon, query, extra, records). Nucleotide FASTA headers use `accession|species|taxid|component`; protein headers use `ACC|gene|product`.

Standalone `annotate` writes `annotation.tsv` (contig, orf, begin, end, strand, aa, gene, product, identity, cover), `genome_qc.tsv` (contig, length, ref, found, truncated, missing, status), and `features.tbl`. Protein identity is percentage; cover is subject coverage fraction.

`report` writes `<outdir>/report.html` unless overridden with `--out`. It discovers samples from GenBank QC tables. It does not execute missing pipeline stages.

## Machine-reading example

```python
import csv
with open('results/s1/abundance/abundance.tsv') as handle:
    for row in csv.DictReader(handle, delimiter='\t'):
        if row['detected'] == 'True':
            print(row['contig'], float(row['mean_depth']))
```

Keep original tables and configuration with results. Intermediate files may be deleted by the implementation; do not rely on their presence.
