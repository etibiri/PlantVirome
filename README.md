# plantvirome

Virus-agnostic pipeline for **RCA (rolling-circle amplification) + Nanopore** plant virome data.
From basecalled reads to circular virus genomes, taxonomy, diversity indices and
GenBank-ready files. Nothing in the code is tied to a host or a virus: hosts, databases and
virus-specific parameters (genome size range, origin motif, species threshold) live in YAML.

**Contents:** [Quick start](#quick-start) · [Install](#install) · [Run](#run) · [Configuration](#configuration) · [What each step does](#what-each-step-does-and-what-to-watch) · [Validation on real data](#validation-on-real-data) · [Tests](#tests) · [Status](#status)

## Quick start

```bash
mamba env create -f environment.yml && mamba activate plantvirome
plantvirome download-db --outdir db/refseq_viral --threads 8      # viral proteins + taxonomy (~320 MB)
plantvirome download-refs --taxon Begomovirus --outdir db/begomovirus
cp "$(plantvirome presets)"/default.yaml my.yaml                  # edit host, databases, species.reference
plantvirome run --config my.yaml --outdir results --sample s1 --reads fastq/s1/
```

Results: `results/s1/<step>/`; `genbank/submission.fsa` + `features.tbl` hold the submission files.

Pipeline (one subcommand per step, each resumable through a `.done` marker):

```
qc → hostdeplete → rca → assemble → classify → species → satellite → abundance → genbank   (per sample)
                                               └→ diversity            (once, all samples)
                                    variety (optional, host organelle markers)
```

## Install

Requires Linux or macOS. External tools come from bioconda, the Python package from pip.

```bash
mamba env create -f environment.yml      # tools + `pip install -e .`
mamba activate plantvirome
pytest                                   # unit + end-to-end tests on simulated data (~2 min)
```

Container (Docker; Apptainer for the HPC):

```bash
docker build -f containers/Dockerfile -t plantvirome .
apptainer build plantvirome.sif containers/plantvirome.def
```

Tools: `minimap2`, `chopper`, `porechop_abi`, `TideHunter`, `DIAMOND`, `taxonkit`, `Flye` (only for `assemble.method: flye`), `Racon` (polishing)
(Python: `typer`, `pydantic`, `pyyaml`, `numpy`, `scipy`, `pyrodigal-gv`).
Tests that need a missing tool are skipped, not failed.

## Run

```bash
# one sample, locally (reads: FASTQ(.gz) files or a directory)
plantvirome run --config my.yaml --outdir results --sample s1 --reads fastq/s1/

# many samples on Slurm: writes results/slurm/<step>.<sample>.sh, chained with afterok
plantvirome submit --config my.yaml --outdir results --sample s1 --sample s2 --dry-run
plantvirome submit --config my.yaml --outdir results --sample s1 --sample s2

# cohort step after all samples are done (also part of `submit`)
plantvirome diversity --config my.yaml --outdir results
```

Individual steps: `plantvirome qc|hostdeplete|rca|assemble|classify|species|satellite|abundance|genbank|variety
--config … --outdir … --sample …` (`--force` reruns a finished step).
Logs are JSON lines (one object per event) on stderr; under Slurm they land in
`results/slurm/logs/`.

Without `--reads`, `qc` reads `results/<sample>/input/`.

### Databases

`classify` needs, in `databases`:

* `viral_protein` — a DIAMOND database **built with taxonomy**,
* `taxdump` — directory with NCBI `nodes.dmp`, `names.dmp`, `merged.dmp`, `delnodes.dmp`.

Build both from NCBI RefSeq viral proteins (about 320 MB download, 3 minutes, ~350 MB on disk):

```bash
plantvirome download-db --outdir db --threads 8      # add --keep-raw to keep the downloads
```

It prints the two lines to paste under `databases:` and records the source URLs and date in
`db/download.json` (cite it in your methods). Taxids come from the RefSeq `.gpff` files, so no
multi-GB accession2taxid file is needed. To use another protein set, build it yourself with
`diamond makedb --in x.faa -d x --taxonmap … --taxonnodes … --taxonnames …`.
Because related species share near-identical proteins, the LCA often stops at genus
(a conserved coat protein of a cassava mosaic virus classified as *Begomovirus*): species-level
calls need nucleotide comparison of whole genomes, which `plantvirome` does not do.

### Reference genomes for species calls (optional)

```bash
plantvirome download-refs --taxon Begomovirus --outdir db/begomovirus   # ~1 min, 725 RefSeq genomes
```

Fetches the RefSeq genomes of a taxon from NCBI (Entrez) into `refs.fasta`
(`accession|species|taxid|component`, component `A` = DNA-A or monopartite, `B` = DNA-B,
`satellite`), plus `refs.tsv` and `download.json`. Point `species.reference` at `refs.fasta`.
Without it the `species` step is skipped and nothing else changes.
`--extra ACC=TAXID` (repeatable) adds non-RefSeq records, labelled with the species taxid
`TAXID` (without it, the record's own, often strain-level, taxon), e.g.
`--extra AJ717531.1=62079 --extra AJ704962.1=62079` for EACMV isolates.

### Configuration

Start from `default.yaml`; presets: `begomovirus.yaml` (genome size range, 91 %
species threshold, `TAATATTAC` origin), `slurm.yaml` (partition, resources per step). They ship
with the package: `cp "$(plantvirome presets)"/default.yaml my.yaml` (source: `src/plantvirome/presets/`).
Unknown keys are rejected. Validate with `plantvirome validate-config my.yaml`.

| Section | Key parameters (default) |
|---|---|
| `host` | `references` (host FASTA, may be partial or empty), `variety_references` (organelles/markers) |
| `databases` | `viral_protein`, `taxdump` |
| `qc` | `min_length` 200, `max_length` none, `min_quality` 10, `trim_adapters` true |
| `hostdeplete` | `min_query_cov` 0.5, `min_identity` 0.8 |
| `rca` | `min_copies` 2, `min_period` 300, `max_period` 20000, `min_read_cover` 0.8 |
| `assemble` | `method` units/flye, `flye_mode` nano-hq, `flye_reads` nonhost/qc/raw/viral, `flye_viral_evalue` 1e-5, `flye_max_bases` 20000000, `flye_collapse_multimers` true, `flye_min_coverage` 15; units method: `min_identity` 0.85, `min_cover` 0.9, `min_cluster_units` 3, `min_units` 20, `circ_min_support` 3; polishing: `polish_rounds` 2 (0 = off), `polish_medaka_model` null, `polish_max_bases` 50000000 |
| `classify` | `evalue` 1e-5, `sensitivity` sensitive, `top_pct` 10, `tiers` close ≥85 / related ≥60 / distant ≥35 (protein identity %) |
| `species` | `reference` (none = step skipped), `taxon`, `species_threshold` 0.91, `strain_threshold` none (begomovirus: 0.94), `min_cover` 0.8, `borderline_margin` 0.01 |
| `satellite` | `groups` {name: `reference`, `species_threshold`, `min_length`, `max_length`}, `min_cover` 0.8, `min_ref_cover` 0.8 |
| `abundance` | `min_identity` 0.8, `min_read_cover` 0.5, `min_breadth` 0.9, `chimera_min_frac` 0.2 |
| `diversity` | `cluster_identity` 0.90, `cluster_min_cover` 0.80, `exclude_unclassified` false, `blanks` [], `blank_ratio` 10 |
| `genbank` | `min_length` 200, `max_n_fraction` 0.01, `min_depth` 20, `allowed_tiers`, `submit_partial` false, `origin_motif`/`origin_offset`/`origin_max_mismatch` 0, `orient_by_reference` false, `min_orf_aa` 60, `metadata`, `metadata_csv` |
| `variety` | `min_depth` 10, `min_alt_frac` 0.8, `complete_breadth` 0.9 |
| `slurm` | `partition`, `account`, `setup` (shell lines), `default` and per-`steps` `cpus`/`mem_gb`/`time` |

## What each step does, and what to watch

Layout: `results/<sample>/<step>/`.

**qc** — `porechop_abi` adapter trimming (no internal splitting; set `trim_adapters: false`
for dorado output that already trimmed adapters and barcodes, since the ab-initio adapter search
takes many minutes per 100k reads) and `chopper` length/quality filter. Outputs `reads.qc.fastq.gz`, `stats.json`. *Do not set `max_length` low*: concatemers
of 10–30 kb are the signal. Do not raise `min_quality` much; later steps use the extra copies
to correct errors.

**hostdeplete** — maps reads to the host panel (`minimap2 -c`); a read is host if alignments
cover ≥ `min_query_cov` of it. Reads are split into `reads.host/nonhost.fastq.gz`, never
deleted. With an incomplete host genome, reads from missing regions stay in the non-host
set (classification removes them later); reads from endogenous viral elements in the host
panel are labelled host.

**rca** — `TideHunter` finds the tandem repeat in each read and calls an error-corrected
consensus of one genome copy ("unit"). Classes: `clean` (one repeat region covers ≥ 80 % of
the read), `multi`/`partial` (putative chimeras from template switching; units go to
`units.flagged.fasta`, never into assembly), `untandem` (no concatemer, not used). Set
`min_period`/`max_period` around the genome sizes you expect (satellites ~1.3 kb to
bipartite/ssDNA genomes ~3 kb). Chimeras between near-identical genomes can look clean.

**assemble** — two methods, selected with `assemble.method`:

* `units` (default) — units are clustered and polished directly (seed + majority vote; see the
  module docstring). Fast and deterministic. Contigs are circular by construction
  (`circ_support` = number of units). Strains closer than `min_identity` collapse into one
  majority consensus; samples with fewer than `min_units` clean units give an empty assembly.
* `flye` — de novo assembly of the **raw** host-depleted reads with `Flye --meta`
  (`flye_reads: qc` uses all QC'd reads; `flye_reads: raw` uses the unfiltered, untrimmed reads, which `qc` then keeps as `qc/raw.fastq.gz`, so set it before running `qc`; `flye_reads: viral` runs DIAMOND blastx on the QC'd reads against `databases.viral_protein` (evalue `flye_viral_evalue`) and assembles only the reads with a hit, host-labelled ones included, before the `flye_max_bases` subsampling). Raw concatemers make Flye assemble tandem multimers
  (a 2.7 kb genome comes out as a 13.5 kb "circular" contig), so such contigs are collapsed to
  one genome copy with TideHunter (`flye_collapse_multimers`; `circ_support` = copies found).
  It is slow on deep, redundant data (about 1.5 min for 4 Mb, 4 threads), so reads are randomly
  subsampled to `flye_max_bases` (20 Mb by default; `null` = all): **rare viruses can be lost
  when subsampling**. Chimeric reads are not filtered here, and Flye was unstable on the
  pre-corrected units, which is why `units` does not use it. Running both methods on the same
  sample and comparing the contigs is a good consistency check.

  *Polishing* (both methods): `polish_rounds` rounds (default 2) of `Racon` with the host-depleted
  reads (subsampled to `polish_max_bases`; minimap2 `map-ont`, one alignment per read, so a
  concatemer counts once per round), then, if `polish_medaka_model` is set (e.g.
  `r1041_e82_400bps_sup_v5.2.0`; it must match the basecalling model), one `Medaka` round.
  Circular contigs are padded with their own other end and cut back at an anchor k-mer, so
  the junction is polished too (Racon alone trims the ends, or with `--no-trimming` inserts
  bases at window edges); the origin moves by about 10 bp per round, which `genbank`
  re-fixes. Contigs under 300 bp, without read support, or whose length changes by more
  than 5 % stay unpolished. Pre-polish sequences are in `contigs.prepolish.fasta`.
  Medaka is **not** in `environment.yml` (heavy, and its conda solve was not tested with the
  other tools here): install it in its own environment and put `medaka_consensus`, `bgzip`
  and `tabix` on the `PATH`. On two real SUP contigs (barcode01, about 2.8 kb), Racon changed
  2 and 17 positions relative to the units consensus, and Medaka then reverted almost all of
  them (0 and 2 differences left versus the units consensus): Racon's edits looked like
  errors, not corrections. That is two contigs and no truth set, so treat it as a hint:
  for SUP data prefer `polish_rounds: 0` with Medaka, or no polishing, and confirm on your
  own data. Polishing cannot repair a consensus built from the wrong strain mix, or errors
  shared by all reads.

**classify** — `DIAMOND blastx` (frameshift-tolerant) + LCA over hits within `top_pct`
of the best (`taxonkit`). `taxonomy.tsv` has taxon, rank, lineage, best identity, query
coverage and a tier. Tiers are protein-identity bands, **not** ICTV species thresholds —
tune them per virus group. No hit ⇒ `unclassified` (novel virus, protein-free satellite,
host or organelle sequence).

**species** (optional) — nucleotide-level species assignment, because protein hits often stop
at genus. Each contig is aligned (`minimap2 -x asm20`) to the reference genomes and gets, in
`species.tsv`: `known_species` (identity ≥ `species_threshold` over ≥ 80 % of the contig; the
species of the best reference), `novel_species_candidate` (below it; the nearest species is
reported), `no_reference_match`, or `other_component` (best hit is DNA-B or a satellite: no species
decision, since the threshold applies to DNA-A). Caveats: `borderline` (within 1 point of the
threshold), `partial_alignment`, `new_strain` (below `strain_threshold`). Limits: identity is
alignment-based and reads ~0.5 points low at 91 %; alignments fragment below ~86 % identity, so
more divergent contigs are reported by coverage only; references are RefSeq exemplars, not
every member of a species. **Confirm every borderline and novel call with a multiple alignment
(e.g. SDT or MAFFT) and the current ICTV criteria** before naming anything. The species name is
the NCBI organism of the closest reference (can be a strain-level taxon, or a new ICTV binomial
such as *Begomovirus manihotis*). `genbank` uses a species call for the organism name.

**satellite** (optional) — satellite DNAs (alpha-, beta-, deltasatellites) are circular, 1 to 1.4 kb
and share little with the helper virus, so they get their own step. Build one reference set per
group (`plantvirome download-refs --taxon Alphasatellitidae --outdir db/alphasatellite`, likewise
`Tolecusatellitidae` for betasatellites and `Deltasatellite`) and list them under
`satellite.groups` with a length window and a species threshold. Contigs inside a group's window
are aligned to its references and called `known_satellite`, `novel_satellite_candidate`
(below the threshold), or `satellite_related` (group without a threshold); contigs the protein
search put in a satellite family but with no nucleotide match are `protein_only_candidate`.
`species.tsv`-style columns, including the reference start used by `genbank` for orientation.
ICTV species thresholds (check the current criteria): alphasatellites 88 % (Geminialphasatellitinae)
or 80 % (Nanoalphasatellitinae), betasatellites and deltasatellites 91 %. Limits: nucleotide search
finds satellites down to roughly 85 % identity to a reference; divergent alphasatellites show up
only through their Rep protein, and betasatellites (one short protein) mostly not at all.
A 1 to 2 kb circular contig is not evidence of a satellite: defective DNAs and phi29 artifacts
fall in the same window.

**abundance** — reads re-mapped to contigs; abundance is **mean depth** (aligned bases /
length), not read counts, because a concatemer carries many copies. Reports breadth,
depth CV, a `detected` flag, relative abundance among detected contigs, and contig pairs
joined by chimeric reads (`chimeras.tsv`). RCA amplifies unevenly and favours small circular
DNA, so abundances are semi-quantitative: use them to rank, not as viral loads.

**diversity** (cohort) — contigs of all samples are clustered into vOTUs (≥ `cluster_identity`
over ≥ `cluster_min_cover`), so novel viruses count without a database hit. Alpha: observed
vOTUs, Shannon, Simpson, Pielou, Chao1. Beta: Bray-Curtis (relative depth), Jaccard
(presence/absence), Aitchison (CLR); PCoA of Bray-Curtis for ≥ 3 samples. Limits: this is
the diversity of the **RCA-amplifiable** virome (circular DNA viruses and satellites; most
RNA viruses are missed); Chao1 treats reads as individuals, which concatemers violate (read
it as a rough lower bound); richness depends on the identity threshold; no rarefaction
is applied, so compare samples of very different depth with care.

**Negative controls** — name them in `diversity.blanks`. They go through every step, are
clustered with the samples, and are left out of alpha/beta diversity. `contamination.tsv`
lists, for each contig whose vOTU is also in a blank, the ratio of its depth to the blank's;
below `blank_ratio` (10×) it is flagged `possible_contamination`, and `genbank` then sends
the contig to review. Run `diversity` before `genbank` so the file exists. A ratio is only a
screen: index hopping from a high-titre sample into the blank looks the same as
contamination, so check the flagged vOTUs against the barcodes next to them.

**genbank** — per-contig status `submit` / `review` / `reject` with reasons in
`contigs.qc.tsv`. Checks: length, ambiguous bases, depth, ID length (≤ 25), taxonomy tier,
circularity, chimeric-read share, origin found exactly once. Circular genomes are rotated
to start at `origin_motif[origin_offset]`. With `orient_by_reference` the strand is taken from the
best reference genome (species step) and the motif is searched on that strand only; this avoids
the double hit of palindromic motifs (the begomovirus nonanucleotide `TAATATTA` is its own
reverse complement) and makes `origin_max_mismatch: 1` usable for consensus errors. If the motif
is not unique the contig starts where the reference starts (`origin_from_reference` note).
Without reference orientation both strands are searched. ORFs come from `pyrodigal-gv`;
`features.tbl` lists genes/CDS as "hypothetical protein" (`orf1`, `orf2`, …) because no
curated gene names are shipped. `submission.fsa` has table2asn-style definition lines
with `[organism=…][moltype=genomic][molecule=DNA][topology=…]` plus your `metadata`.
**You must check** the proposed organism (species name, else `Genus sp.`, else the contig
goes to review), fill country/collection date, and validate with NCBI's tool, which this
package does not run:
`table2asn -i submission.fsa -f features.tbl -t template.sbt -V vb`.
ORFs crossing the origin are missed (fine when the origin is intergenic, as in begomoviruses).

**variety** (optional) — maps all QC'd reads to `host.variety_references`, calls SNVs
(`variants.tsv`), writes `consensus.fasta` with `N` where depth < `min_depth` and
`coverage.tsv` flagged **PARTIAL** unless ≥ 90 % of each reference reaches that depth.
Coverage of host DNA in an RCA virome is partial and uneven by nature. SNVs only (no
indels), organelles assumed homoplasmic, and copies of one concatemer are not independent
evidence. Naming a cultivar further needs a panel of known cultivar haplotypes (not
included).

## Validation on real data

The pipeline was run end to end on 18 real sweetpotato (*Ipomoea batatas*) RCA-MinION samples from
Côte d'Ivoire (CI001 to CI018, collected June to August 2023; DNA from dried leaves, CTAB; MinION,
dorado SUP r10.4.1 e8.2 400bps v5.0.0). Sequencing metadata and the published GenBank elements per
sample come from `metadonnees_harmonisees.xlsx` (not shipped). Host panel: sweetpotato
(ipoBat4, GCA_002525835.2), sweetpotato chloroplast (NC_026703.1) and yam (*Dioscorea cayenensis*
subsp. *rotundata*, GCF_009730915.1). Config: `run_config_sweetpotato.yaml`; all 18 samples ran
through `qc` to `genbank` plus the cohort `diversity` step with no step failure.

Reads: 369,173 reads after QC (6,950 to 39,468 per sample). 33 to 98 % of reads were host, which is
expected for RCA on leaf DNA. `*` marks samples whose SRA run is in the list of runs used for testing
(the other four runs of that list are Beninese samples, barcodes 56 to 73, not analysed here).

| Sample | Barcode | SRA | Locality code | Date | QC reads | Host % | Contigs | Species calls (pipeline) | GenBank submit/review/reject | Published elements |
|---|---|---|---|---|---|---|---|---|---|---|
| CI001* | barcode01 | SRR37721847 | LOH_YOC_BOR | 14-Jun-2023 | 24,127 | 96 | 6 | 0 known; 0 novel cand. | 0/4/2 | SPLCD, SPLCV |
| CI002 | barcode02 | SRR37721846 | BEL_TIE_TIE | 15-Jun-2023 | 24,307 | 98 | 3 | 1 known (LCV); 1 novel cand. | 0/3/0 | SPLCD, SPLCV |
| CI003 | barcode03 | SRR37721837 | GBE_BOU_AIR | 15-Jun-2023 | 25,475 | 96 | 7 | 0 known; 1 novel cand. | 0/6/1 | SPLCV |
| CI004 | barcode04 | SRR37721836 | GBE_BOU_CMA | 16-Jun-2023 | 25,092 | 98 | 2 | 0 known; 0 novel cand. | 0/1/1 | SPLCV |
| CI005* | barcode05 | SRR37721835 | SUD_ABE_BOR | 17-Jun-2023 | 6,950 | 33 | 7 | 2 known (LC GeorgiaV, LCV); 3 novel cand. | 2/5/0 | SPLCD, SPLCV, alphasatellite |
| CI006* | barcode06 | SRR37721834 | TCH_NAS_NAS | 31-Aug-2023 | 39,468 | 79 | 51 | 0 known; 1 novel cand. | 0/34/17 | SPLCD, SPLCV, alphasatellite |
| CI007 | barcode07 | SRR37721833 | BAF_TOU_BOO | 10-Jun-2023 | 15,554 | 92 | 4 | 0 known; 0 novel cand. | 0/3/1 | SPLCV |
| CI008 | barcode08 | SRR37721832 | HAU_GON_TIE | 11-Jun-2023 | 16,567 | 80 | 11 | 3 known (LC LanzaroteV, LCV); 1 novel cand. | 1/9/1 | SPLCV |
| CI009 | barcode09 | SRR37721831 | GBE_BOU_CEN | 15-Jun-2023 | 9,299 | 83 | 10 | 1 known (LCV); 0 novel cand. | 0/5/5 | SPLCV |
| CI010 | barcode10 | SRR37721830 | GBE_BOU_MON | 15-Jun-2023 | 32,367 | 89 | 17 | 2 known (LCV); 1 novel cand. | 1/9/7 | SPLCV |
| CI011 | barcode11 | SRR37721845 | TON_DAN_TIE | 09-Jun-2023 | 31,475 | 70 | 56 | 6 known (LCV); 0 novel cand. | 1/22/33 | SPLCD, SPLCV |
| CI012 | barcode12 | SRR37721844 | TON_DAN_TIE | 09-Jun-2023 | 12,827 | 88 | 5 | 0 known; 0 novel cand. | 0/3/2 | SPLCD, SPLCV |
| CI013 | barcode13 | SRR37721843 | GRA_DAB_SAV | 12-Jun-2023 | 8,090 | 89 | 4 | 0 known; 0 novel cand. | 0/3/1 | SPLCV |
| CI014* | barcode14 | SRR37721842 | GOH_GAG_MAR | 08-Jun-2023 | 29,352 | 73 | 18 | 3 known (LCV); 5 novel cand. | 2/11/5 | SPLCD, SPLCV |
| CI015 | barcode15 | SRR37721841 | BAG_BOU_FOD | 03-Aug-2023 | 24,906 | 92 | 4 | 0 known; 0 novel cand. | 0/4/0 | SPLCD, SPLCV |
| CI016 | barcode16 | SRR37721840 | LAG_ANY_MIR | 12-Jun-2023 | 19,741 | 90 | 11 | 2 known (LC LanzaroteV, LCV); 0 novel cand. | 1/7/3 | SPLCV |
| CI017 | barcode17 | SRR37721839 | LAG_ANY_GRA | 12-Jun-2023 | 13,631 | 54 | 14 | 5 known (LC GeorgiaV, LCV, golden vein associatedV); 5 novel cand. | 2/11/1 | SPLCD, SPLCV |
| CI018 | barcode18 | SRR37721838 | GBE_BOU_AIR | 15-Jun-2023 | 9,945 | 88 | 5 | 0 known; 0 novel cand. | 0/4/1 | SPLCV |

Locality codes are the isolate codes as deposited (region, department, site). "Published elements"
are the GenBank records already deposited for that sample (SPLCV genome, SPLCD deltasatellite,
alphasatellite). Species calls are `species.tsv` results, **not confirmed**: every
`novel_species_candidate` and `borderline` call needs a multiple alignment (SDT or MAFFT) and the current
ICTV criteria.

What this run shows, and what it does not:

* Reference-based calls found mostly *Sweet potato leaf curl virus*, with *Sweet potato leaf curl Lanzarote virus*, *Georgia virus* and *Sweet potato golden vein associated virus* in some samples.
* `species` called several contigs per sample as `no_reference_match` (192 over the 18 samples). They may be other circular DNAs, defective molecules or RCA artefacts; they were not investigated.
* The `satellite` step was **not** run (no satellite groups configured), so deltasatellites and alphasatellites listed as published are not compared with the pipeline output, except one alphasatellite found by protein search in CI005.
* GenBank triage (all 18 samples, 235 contigs): 10 `submit`, 144 `review`, 81 `reject`.
* Thresholds were left at defaults.

### Comparison with the published genomes

The 29 sequences submitted to GenBank from these samples (`Genome_sequence.fasta`: 18 SPLCV, 9 SPLCD,
2 alphasatellites; assembled with Flye v2.9.6) were aligned (`minimap2 -x asm20`, published sequence
doubled to allow for circularity) to the contigs of the same sample. Identity is matches over aligned
bases; "contig covered" is the part of the contig that aligns. Depth comes from the host-depleted reads
mapped to the published sequence.

| Published | Element | Sample | Length | Mean depth (non-host reads) | Best contig | Contig length | Identity % | Contig covered % |
|---|---|---|---|---|---|---|---|---|
| Seq1 | SPLCV | CI001 | 2827 | 3x | none | - | - | - |
| Seq2 | SPLCV | CI002 | 2827 | 65x | CI002_c1 | 1431 | 99.8 | 80 |
| Seq3 | SPLCV | CI003 | 2828 | 23x | CI003_c1 | 1377 | 100.0 | 62 |
| Seq4 | SPLCV | CI004 | 2827 | 4x | none | - | - | - |
| Seq5 (partial) | SPLCV | CI005 | 2649 | 723x | CI005_c6 | 2843 | 96.9 | 88 |
| Seq6 | SPLCV | CI006 | 2829 | 15x | CI006_c6 | 695 | 91.7 | 52 |
| Seq7 (partial) | SPLCV | CI007 | 1964 | 6x | none | - | - | - |
| Seq8 | SPLCV | CI008 | 2829 | 535x | CI008_c5 | 1167 | 91.1 | 100 |
| Seq9 | SPLCV | CI009 | 2828 | 111x | CI009_c1 | 1393 | 99.9 | 60 |
| Seq10 | SPLCV | CI010 | 2825 | 134x | CI010_c2 | 2825 | 99.0 | 100 |
| Seq11 | SPLCV | CI011 | 2828 | 1269x | CI011_c4 | 2829 | 99.8 | 100 |
| Seq12 (partial) | SPLCV | CI012 | 2686 | 5x | none | - | - | - |
| Seq13 | SPLCV | CI013 | 2832 | 16x | none | - | - | - |
| Seq14 | SPLCV | CI014 | 2829 | 1526x | CI014_c3 | 2830 | 99.3 | 100 |
| Seq15 (partial) | SPLCV | CI015 | 2297 | 2x | none | - | - | - |
| Seq16 | SPLCV | CI016 | 2828 | 32x | CI016_c4 | 2843 | 99.6 | 89 |
| Seq17 | SPLCV | CI017 | 2828 | 1130x | CI017_c9 | 2828 | 97.6 | 100 |
| Seq18 (partial) | SPLCV | CI018 | 1126 | 1x | none | - | - | - |
| Seq19 | SPLCD | CI001 | 705 | 7x | CI001_c5 | 705 | 99.9 | 100 |
| Seq20 | SPLCD | CI002 | 707 | 4x | none | - | - | - |
| Seq21 | SPLCD | CI005 | 705 | 1x | none | - | - | - |
| Seq22 | SPLCD | CI006 | 704 | 4260x | CI006_c1 | 704 | 100.0 | 100 |
| Seq23 | SPLCD | CI011 | 706 | 2x | none | - | - | - |
| Seq24 | SPLCD | CI012 | 706 | 6x | none | - | - | - |
| Seq25 | SPLCD | CI014 | 704 | 2x | none | - | - | - |
| Seq26 | SPLCD | CI015 | 706 | 1x | none | - | - | - |
| Seq27 | SPLCD | CI017 | 704 | 6x | none | - | - | - |
| Seq28 (partial) | alpha | CI005 | 1105 | 1113x | CI005_c2 | 1386 | 100.0 | 80 |
| Seq29 | alpha | CI006 | 1367 | 8x | CI006_c36 | 1367 | 99.9 | 100 |

With thresholds of at least 90 % identity and 80 % of the contig covered: **SPLCV 8/18, SPLCD 2/9,
alphasatellites 1/2** were recovered by a contig. This is a recovery count against one reference set, not
a sensitivity estimate, and the published sequences are not a truth set (per the submission notes they were assembled with Flye).

* Identity of the recovered contigs is 91 to 100 % (91.1 % for a 1,167 bp CI008 contig, 96.9 % for CI005 and 97.6 % for CI017; the others 99 % or more).
* The criterion above counts a contig that covers 80 % of itself, so **half-length contigs count as
  recovered** (CI002_c1, 1,431 bp, for a 2,827 bp genome). Requiring a contig of at least 90 % of the published length with at
  least 90 % identity leaves **6/18 SPLCV** (CI005, CI010, CI011, CI014, CI016, CI017).
* CI002, CI003 and CI009 have the virus at 65x, 23x and 111x depth, yet the best contig is only about 1.4 kb (half a genome). For CI009, the reads are mostly half-size molecules (next bullet). CI006 (15x) and CI013 (16x) have no contig of the right
  size either. This is the main failure to investigate (try `assemble.method: flye`, lower
  `min_units`/`min_cluster_units`, look at chimeric units).
* **CI009 reads (RCA units and depth profile).** The 111x mean depth hides an uneven profile: over the published genome (2,828 bp) the depth is about 300x between positions 1,800 and 2,828 and 0 to 400 (a region of about 1.4 kb that wraps around the end of the published sequence), and only 8 to 13x over the rest. Of the 171 clean RCA units, 57 are 1.3 to 1.4 kb and align to that region only; 2 units cover the whole genome, 3 are about 2.8 kb in total and 107 are 300 to 700 bp, of which 106 do not align to the published genome at all (not identified). So most RCA molecules in this sample look like half-size circles carrying that region, and the full-length genome is present at roughly 10x, below the `min_units` 20 default. That explains the 1.4 kb contigs. Whether these are real deletion derivatives (defective DNAs, which are known in begomoviruses) or artefacts of RCA/phi29 is **not** established here: it needs PCR or long-read confirmation. Median mapped read length is 960 bp, so most reads are not long concatemers.
* **Same analysis on CI002 and CI003.** *CI002* (75 clean units, 187 reads mapped to the published genome): depth is 119 to 148x between positions 1,600 and 2,827 and 5 to 7x between 0 and 1,200, so the same uneven profile as CI009. Units: 43 of 0.7 to 1.7 kb (all 43 aligned units of that size start in the 800 to 2,800 range), 10 of about 2.8 kb, 22 under 700 bp; 39 of 75 units do not align to the published genome. *CI003* (108 clean units, 65 mapped reads): the profile is flat to mildly uneven (12 to 16x for positions 0 to 1,600, 31 to 39x above 1,600), so no strong half-size signal; only 3 units are about 2.8 kb, 21 are 0.7 to 1.7 kb, 83 are under 700 bp, and 94 of 108 units do not align to the published genome, so most RCA circles in this sample are something else (not identified). CI003 is simply shallow for SPLCV (about 12 to 39x), which fits its fragmented contigs. Same caveat as CI009: whether half-size molecules are real defective DNAs or artefacts is not established.
* **Flye on CI002, CI003 and CI009** (`run_config_sweetpotato_flye.yaml`, host-depleted reads, same polishing): no full-length genome either. The contigs are fragments or rearranged pieces of the published genome (for example CI009_c6, 1,529 bp, aligns end to end at 97.6 %; CI003 gives pieces of 0.4 to 2.2 kb, one of which has 704 bp at only 89.6 % identity). Some contigs cannot be matched as a single piece: CI002_c3 (2,721 bp) aligns to the published genome in three separate segments. So switching the method is not enough on these three samples. A different cause (chimeric or multimeric reads, uneven RCA coverage) was not investigated.
* **Flye on the raw reads** (`flye --nano-hq --meta`, run by hand on the unfiltered FASTQ, no `qc`, host depletion, multimer collapse or polishing) for the same three samples: CI002 gives the same 1,431 bp contig and a 2,785 bp contig that aligns to the published genome in three segments (91 to 99.8 %). CI003 gives a 2,753 bp contig (published 2,828 bp) that aligns in two segments of 1.2 to 1.3 kb at 99.6 to 99.7 % with about 100 bp unaligned between them: the closest result so far, but not verified as a complete genome. CI009 gives a 5,573 bp contig whose alignments to the published genome come in five pieces (it looks like a multimer, not checked) and 1.4 kb contigs. These contigs are raw assembler output and were not circularity-checked, so they are not comparable with pipeline contigs.
* The other misses (CI001, CI004, CI007, CI012, CI015, CI018 and most deltasatellites) have less than about 10x depth; for CI001, CI004 and CI012 only about 20 raw reads map to the published genome. Very low depth can still give a contig (the CI001 and CI006 satellite contigs are at 7x and 8x), so depth alone does not explain every miss.
* The contigs that match no published sequence were not examined.

### Yam (Dioscorea) samples and badnaviruses: a limit of the `rca` step

The pipeline was also run on 20 yam (*Dioscorea cayenensis* subsp. *rotundata*) RCA-MinION barcodes
(dorado SUP v4.1.0; `run_config_yam.yaml`, host panel: yam genome TDr96_F1 v2 + chloroplast NC_024170.1,
species references: 80 RefSeq badnaviruses with an indicative 80 % threshold). Per-sample host fractions were
48 to 95 %. Dioscorea bacilliform viruses (AL, TR, RT and the base virus) and begomoviruses were found.
Badnaviruses are about 7 kb dsDNA genomes; the pipeline assumes RCA concatemers, so:

* Comparison with the badnavirus read lists you provided (`lectures_virales/*.badna.names`), all 20 samples (lists with at least 100 reads): 3 to 7 % of the listed non-host reads (for example 51 of 1,046 in Y002, 198 of 2,928 in Y016) end up in a clean RCA unit, 17 % in Y019 (15 of 89); the others are `untandem` and are never assembled. For begomoviruses the same figure is 15 to 40 % (Y005, Y009, Y010, Y013, Y014, Y019, Y020).
* A large share of the badnavirus reads is labelled host in some samples (988 of 1,946 in Y003, 2,647 of 3,797 in Y004), which is what the host-depletion note above predicts for viral elements present in the host genome. This was not verified.
* Assembling the listed reads directly with Flye (`--nano-hq --meta`, outside the pipeline, Y002 and Y008 only) gave badnavirus-sized contigs: in Y008 a circular 7,518 bp contig at 437x whose protein hits are 87.7 % identical to the AL virus ORF3; in Y002 a 5,764 bp contig at 458x (79.5 % to DBV ORF3), not circular, so probably partial. Nucleotide identity to the nearest RefSeq badnavirus is only 82 to 85 % over part of the contig. These are candidates: species status needs the RT-RNase H region and the ICTV criteria, and completeness is not established.
* The same Flye assembly on the listed reads of 8 samples (Y002, Y003, Y004, Y005, Y008, Y009, Y010, Y016; not polished) gave contigs of 7.3 to 7.6 kb in 7 of them (all but Y002; circular in Y003 at 61x, Y004 at 20x, Y008 at 437x, Y009 at 25x and Y010 at 5x and 243x, not circular in Y005 at 134x). Protein identity to the nearest RefSeq badnavirus ranges from 53 to 91 %; nucleotide identity (where an alignment exists) is 81 to 87 %. Four circular contigs are about twice that size (Y003 11.3 kb, Y004 14.4 and 14.8 kb, Y009 14.9 kb), which suggests dimers or chimeras, and Y016 gave a 63 kb, 4x contig that is not a genome. The table of all contigs of 3 kb or more is in `results_yam_badna/contigs_summary.md` (not versioned). None of this is checked for completeness or species status.
* Read-support check of the two best candidates (Y008 contig_7, 7,518 bp; Y010 contig_5, 7,473 bp), reads mapped to the contig doubled end to end so that reads crossing the origin align: both are covered along their whole length with no gap (Y008: 223x to 338x per tenth of the genome with the listed reads; Y010: 72x to 167x with the listed reads, 152x to 187x with all non-host reads), 343 to 719 reads cross the junction, 76 to 160 reads are at least 0.9 genome long and 21 to 30 are at least 1.8 genomes long (concatemers). This supports a complete circular molecule of about 7.5 kb. It says nothing about species. Four rounds of Racon polishing (reads of the listed set, contig rotated by half between rounds so the junction is interior; scripts in `results_yam_badna/polish/`) did not measurably change read identity against the contig (median over reads of at least 2 kb: Y008 0.974 before and after; Y010 0.946 before, 0.939 after), and shortened Y008 by 2 bp and Y010 by 33 bp. The unpolished Flye contigs are therefore kept; the residual 3 to 6% mismatch is more likely read error and a mixed viral population than contig error, but this was not tested.
* Species (ICTV badnavirus criterion: below 80% nucleotide identity in the RT-RNase H region, the 579 bp Badna-FP/RP amplicon, motifs `MPFG[LIVM]..A` to `GG[AVIL]CKW`, found in the contig by 6-frame translation; MAFFT alignment against the 53 of the 80 RefSeq badnavirus references in `db/badnavirus` where the same motifs were found; `results_yam_badna/rtrh/`). Y008 contig_7 is 83.9% identical to Dioscorea bacilliform AL virus (NC_038381.1, next best 73.4%): above the threshold, so it falls in the DBALV species. Y010 contig_5 is 77.4% identical to Dioscorea bacilliform virus (NC_009010.1, next best 75.0%): below the threshold, so it is a candidate new species. The two contigs are 69.8% identical to each other. Caveats: only RefSeq genomes were compared (not all GenBank isolates, which could lie closer to Y010); 27 references lacked the motifs and were not compared; the contigs are unpolished; Y010 is only 2.6 points below the threshold. Needs confirmation with a protein-level and phylogenetic analysis before naming a new species.
* In short, for badnaviruses use a read-level assembly (Flye on virus-classified reads) rather than the `units` method.

Reproduce: `bash scripts/download_real_data.sh` fetches the SRA runs once they are public (until then the
download fails with "object has not been published").

### Cassava (*Manihot esculenta*) samples: 96 barcodes, begomoviruses

Second real dataset: cassava RCA-MinION, two flowcells (FBE51130: barcode01 to 48, FBE53174: barcode49 to 96),
dorado SUP r10.4.1 e8.2 400bps v5.2.0; barcode48 and barcode96 are blanks. The raw reads (96 files,
12 GB) are not shipped; the sample sheet is `Selection_de_96_echantillons_test_MinION_08_09_2026_Revise_barcode_V6.xlsx`
(not shipped). Config: `run_config_cassava.yaml` (cassava nuclear assembly GCA_001659605.2 plus chloroplast
NC_010433.1, begomovirus references and satellite references, `species_threshold` 0.91, `min_length` 1000 for
GenBank because phi29 artefacts in this run are 300 to 400 nt, 2 polishing rounds with Medaka
`r1041_e82_400bps_sup_v5.2.0`, blanks used by `diversity`).

These results come from an earlier run (October 2026, before the `flye_reads: raw` option) that was **not
re-run** for this README; they are read from its output (`results_final/final/`).

* All 96 samples completed `qc` to `genbank`. 1,985 contigs: 193 `submit`, 714 `review`, 1,078 `reject`
  (reasons given most often: `too_short` 1,000, `no_reference_genome_match` 826, `taxonomy_weak_or_missing` 804,
  `organism_unresolved` 787, `low_depth` 551; a contig can have several).
* 71 of the 94 non-blank samples have at least one `submit` contig, and so do both blanks (barcode48 and barcode96: 2 contigs each, depth about 100x to 180x against thousands in the samples, so most likely crosstalk between barcodes; they are not removed by the pipeline). The 193 `submit` contigs (189 outside the blanks) are all circular,
  median length 2,745 bp. Species given: *Begomovirus manihotis* 135 (ACMV), East African cassava mosaic Cameroon
  virus 34, *Begomovirus manihotisburkinafasoense* 24. By component call: 94 `known_species`, 99 `other_component`
  (DNA-B-like contigs matched to the nearest component reference).
* Sanger check (`results_final/sanger_vs_nanopore.tsv`): 1,081 Sanger contigs (the files are named
  WAVE177F/WAVE569R; I did not check how they map to barcodes) were compared with the best Nanopore contig; median identity 0.981, 597 at 0.98
  or above, 304 at 0.99 or above. This table was produced by a separate script and its identity is not a
  consensus-accuracy measure (Sanger contigs may be partial and the aligned length is not reported there), so
  it shows that the Nanopore contigs match the Sanger sequences, not how many errors they carry.
* Re-run with the current code (December 2026, `results_cassava/`, same config, Medaka polishing): the same 1,985 contigs (1,984 with the same name) and 190 `submit` (against 193), 710 `review`, 1,085 `reject`; 71 non-blank samples with a `submit` contig, as before. 38 of the 1,984 shared contigs changed status, nearly all of them low-depth contigs of 1 to 1.6 kb moving between `reject` and `review`; among the `submit` contigs, 4 went to `review` (3 now flagged for chimeric reads or a truncated AV1 gene, barcode85_c79 is shorter), 1 to `reject` (barcode27_c19, now 825 bp instead of 2,781 bp) and 2 came from `review`. Only 1,103 of the 1,984 shared contigs have exactly the same sequence (the others differ slightly after polishing; not investigated). Order matters: `genbank` needs the cohort `diversity` table for the blank-contamination flag, so it must run after `diversity` (a first pass without it gave 251 `submit`, 63 of which were contigs the flag would hold for review).
* Not examined here: false negatives (viruses present but not assembled), the blanks' content, and the
  `review` contigs.

### Flye read sets compared: `qc`, `raw`, `viral`

`assemble.method: flye` with `flye_reads` set to `qc`, `raw` and `viral` (Flye `--nano-hq --meta`, collapse of tandem
multimers, `flye_min_coverage` 15, reads subsampled to 20 Mb) was run on 35 samples picked from the runs above:
the 11 sweetpotato samples with a viral signal, 12 yam samples (most badnavirus reads in your lists) and 12 cassava
samples spread from the most to the least viral. A sample counts as having a genome when a contig has the
expected length (2.3 to 3.3 kb for begomoviruses, 6.8 to 8.2 kb for badnaviruses), is circular (Flye or tandem
copies) and at least half of it aligns to a reference of the family (`db/begomovirus` or `db/badnavirus`).
Nothing was polished or checked against published genomes. The scripts are not shipped.

| Samples with at least one genome | `qc` | `raw` | `viral` | any of the three |
|---|---|---|---|---|
| Sweetpotato (11) | 2 | 2 | 1 | 4 |
| Yam (12) | 3 | 3 | 2 | 5 |
| Cassava (12) | 10 | 9 | 12 | 12 |

* Cassava: `viral` gives a genome in all 12 samples, including barcode30 (none with `qc` or `raw`) and barcode95
  (none with `qc`), and often a much higher coverage (barcode03 1,320x to 2,508x, barcode42 359x to 3,228x).
* Sweetpotato and yam: `viral` loses samples that `qc` or `raw` recover (CI005, CI010, CI014; Y009, Y013, Y016) and gains
  CI016 (24x) and Y010 (23x), both close to the coverage threshold. The reason was not investigated: reads of divergent viruses
  missing a DIAMOND hit, or a coverage close to the threshold with a random subsample, are two untested guesses.
* Best use from these data: `viral` for cassava; for sweetpotato and yam run `qc` or `raw` as well and keep the genomes either
  finds (21 of 35 samples against at most 15 with one mode). Eight yam samples and seven sweetpotato samples have no genome in any mode,
  among them Y008, whose 7.5 kb genome is found when Flye is run on the badnavirus read list alone.
* With `viral` and `flye_min_coverage` lowered, more genomes may appear; not tested.

## Tests

```bash
pytest tests/unit          # fast logic tests
pytest tests/integration   # simulated two-sample run: reads → submission files → diversity
```

`tests/simulate.py` builds synthetic circular genomes, RCA concatemers with Nanopore-like
errors, chimeras and host reads, so no real data is needed.

## Status

Developed on Linux (x86_64). Unit and end-to-end tests use simulated data. A first run on 18 real
sweetpotato RCA-MinION samples (see [Validation on real data](#validation-on-real-data)) completed with
default thresholds; 8 of 18 published SPLCV genomes were recovered by a contig (see the comparison) and thresholds still need
tuning. Not tested on a live Slurm cluster (scripts are generated and their command lines checked, but
never submitted), nor by building the Apptainer image. The Docker image builds and passes the test suite.
macOS: every conda tool has osx-64 and osx-arm64 packages on bioconda, but `environment.yml` has not
been installed on a Mac.

## License

MIT, see `LICENSE`.
