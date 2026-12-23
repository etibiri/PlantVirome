# YAML parameter reference

Generated from `src/plantvirome/config.py`. Values are schema defaults, not recommended settings for every dataset.

Unknown fields in model sections are forbidden; `databases`, `metadata`, `groups` and `slurm.steps` are mappings. Numeric bounds and cross-field checks reject invalid thresholds and inverted ranges; optional values may remain null. Cross-field checks include QC lengths, RCA periods, satellite lengths, partial versus full coverage, strain versus species thresholds, motif offsets and Slurm step names. Fractions use 0–1 unless noted; `classify.tiers` uses percentages. Paths are relative to the process working directory, not automatically to the YAML file. `validate-config` checks the schema by default; use `--check-paths` for configured paths and `--steps classify,assemble` to additionally require applicable database keys. File contents and executables are not checked.

`null` disables an optional setting or indicates no value. Model defaults shown as `ClassName()` mean the nested defaults described below.

## Top-level keys

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `provenance` | `Provenance` | `Provenance()` |  |
| `host` | `Host` | `Host()` |  |
| `databases` | `dict[str, Path]` | `{}` |  |
| `qc` | `QC` | `QC()` |  |
| `hostdeplete` | `HostDeplete` | `HostDeplete()` |  |
| `rca` | `RCA` | `RCA()` |  |
| `assemble` | `Assemble` | `Assemble()` |  |
| `classify` | `Classify` | `Classify()` |  |
| `species` | `Species` | `Species()` |  |
| `satellite` | `Satellite` | `Satellite()` |  |
| `abundance` | `Abundance` | `Abundance()` |  |
| `diversity` | `Diversity` | `Diversity()` |  |
| `genbank` | `GenBank` | `GenBank()` |  |
| `variety` | `Variety` | `Variety()` |  |
| `slurm` | `Slurm` | `Slurm()` |  |
| `threads` | `int` | `4` | Schema constraints: ge=1 |

## provenance

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `enabled` | `bool` | `True` |  |
| `fingerprint_mode` | `Literal['none', 'fast', 'sha256']` | `'fast'` |  |
| `record_commands` | `bool` | `True` |  |
| `record_environment` | `bool` | `True` |  |
| `record_inputs` | `bool` | `True` |  |
| `record_outputs` | `bool` | `True` |  |
| `record_databases` | `bool` | `True` |  |

## host

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `name` | `str` | `'unspecified'` |  |
| `references` | `list[Path]` | `[]` | Any mix of nuclear (partial), organelle or transcript FASTA files; may be empty. |
| `variety_references` | `list[Path]` | `[]` | Organelle/marker references used by the optional `variety` step. |

## qc

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_length` | `int` | `200` | Schema constraints: ge=1 |
| `max_length` | `int &#124; None` | `None` | Schema constraints: ge=1 |
| `min_quality` | `float` | `10.0` | Schema constraints: ge=0 |
| `trim_adapters` | `bool` | `True` | Adapter trimming only; internal-adapter splitting is off (RCA reads have none). |

## hostdeplete

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_query_cov` | `float` | `0.5` | A read is host if alignments to the host panel cover >= min_query_cov of it at >= min_identity. Partial references leave residual host reads by design. Schema constraints: ge=0, le=1 |
| `min_identity` | `float` | `0.8` | Schema constraints: ge=0, le=1 |

## rca

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_copies` | `int` | `2` | Tandem-repeat (concatemer) detection; the period is the genome/unit length. Set min/max period to bracket the genome sizes you expect, not a specific virus. Schema constraints: ge=2 |
| `min_period` | `int` | `300` | Schema constraints: ge=1 |
| `max_period` | `int` | `20000` | Schema constraints: ge=1 |
| `min_read_cover` | `float` | `0.8` | A read is "clean" if one repeat region covers >= min_read_cover of it. Schema constraints: ge=0, le=1 |

## assemble

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `method` | `Literal['units', 'flye']` | `'units'` | units: assemble the RCA unit consensus sequences (default, fast, circular by construction). flye: de novo assembly of the raw reads with Flye --meta (see steps/assemble.py). |
| `flye_mode` | `str` | `'nano-hq'` | flye --<flye_mode> |
| `flye_reads` | `Literal['nonhost', 'qc', 'raw', 'viral']` | `'nonhost'` | nonhost: host-depleted reads; qc: all QC'd reads; raw: unfiltered, untrimmed reads (kept by qc); viral: QC'd reads with a DIAMOND hit to databases.viral_protein (also reads labelled host, e.g. endogenous viral elements), then Flye on those only: enriches rare viruses before assembly. |
| `flye_viral_evalue` | `float` | `1e-05` | Schema constraints: gt=0 |
| `flye_max_bases` | `int &#124; None` | `20000000` | Random subsample of the reads to about this many bases before Flye (None = use all). Concatemers are highly redundant; deep input makes Flye very slow and memory hungry. Schema constraints: ge=0 |
| `flye_seed` | `int` | `1` |  |
| `flye_collapse_multimers` | `bool` | `True` | Collapse contigs made of tandem copies of the genome (always the case for raw RCA reads). |
| `flye_min_coverage` | `float` | `15.0` | Drop Flye contigs below this Flye-reported depth (on the subsampled input): chimeras and mis-joined concatemers sit at 3-10x, real genomes and variants at >= 17x (barcode01, 80 Mb). Schema constraints: ge=0 |
| `min_identity` | `float` | `0.85` | Units (one genome copy each, random rotation/strand) join a cluster if they align to the seed unit (written twice, to absorb rotation) at >= min_identity over >= min_cover. Schema constraints: ge=0, le=1 |
| `min_cover` | `float` | `0.9` | Schema constraints: ge=0, le=1 |
| `min_cluster_units` | `int` | `3` | Clusters with fewer units are noise and are dropped. Schema constraints: ge=1 |
| `min_units` | `int` | `20` | Below this many clean units the sample is reported as empty, not an error. Schema constraints: ge=0 |
| `circ_min_support` | `int` | `3` | Contigs are circular by construction (built from concatemers); this many independent units are required before the circular flag is set. Schema constraints: ge=1 |
| `polish_rounds` | `int` | `2` | Racon polishing of the final contigs with the host-depleted reads (0 = off). Circular contigs are padded with their own ends so the junction is polished too. Schema constraints: ge=0 |
| `polish_medaka_model` | `str &#124; None` | `None` | Medaka model of the basecaller used, e.g. r1041_e82_400bps_sup_v5.2.0 (None = no Medaka). Runs once after Racon; `medaka tools list_models` shows the installed models. |
| `polish_max_bases` | `int &#124; None` | `50000000` | subsample the reads to about this many bases Schema constraints: ge=0 |

## classify

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `evalue` | `float` | `1e-05` | Required in `databases`: viral_protein (DIAMOND .dmnd built with --taxonmap and --taxonnodes) and taxdump (directory with NCBI nodes.dmp / names.dmp). Schema constraints: gt=0 |
| `sensitivity` | `str` | `'sensitive'` | diamond --<sensitivity> |
| `top_pct` | `float` | `10.0` | Hits within top_pct % of the best bitscore are combined by LCA. Schema constraints: ge=0, le=100 |
| `tiers` | `list[tuple[float, str]]` | `[(85.0, 'close'), (60.0, 'related'), (35.0, 'distant')]` | (min protein identity %, label), highest first. Below the last: "unclassified". |

## species

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `reference` | `Path &#124; None` | `None` | Optional nucleotide-level species assignment against reference genomes made by `plantvirome download-refs`. The step is skipped when `reference` is not set. |
| `taxon` | `str &#124; None` | `None` | genus name, used to label novel candidates ("<taxon> sp.") |
| `species_threshold` | `float` | `0.91` | Pairwise identity at/above which a contig belongs to the reference's species. Begomovirus DNA-A: 0.91 (ICTV, Brown et al. 2015); check the current ICTV criteria. Schema constraints: ge=0, le=1 |
| `strain_threshold` | `float &#124; None` | `None` | begomovirus: 0.94; None = no strain call Schema constraints: ge=0, le=1 |
| `min_cover` | `float` | `0.8` | aligned fraction of the contig for a full comparison Schema constraints: ge=0, le=1 |
| `min_partial_cover` | `float` | `0.3` | below this there is no usable alignment at all Schema constraints: ge=0, le=1 |
| `borderline_margin` | `float` | `0.01` | &#124;identity - threshold&#124; below this is flagged borderline Schema constraints: ge=0, le=1 |
| `min_ref_cover` | `float` | `0.8` | A contig covering less of the reference genome than this is a fragment (defective or subgenomic DNA, or an assembly piece), not a complete genome: caveat partial_genome. Schema constraints: ge=0, le=1 |

## satellite

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `groups` | `dict[str, SatelliteGroup]` | `{}` | Optional: {group_name: SatelliteGroup}. The step is skipped when empty. |
| `min_cover` | `float` | `0.8` | Schema constraints: ge=0, le=1 |
| `min_partial_cover` | `float` | `0.3` | Schema constraints: ge=0, le=1 |
| `min_ref_cover` | `float` | `0.8` | Schema constraints: ge=0, le=1 |
| `borderline_margin` | `float` | `0.01` | Schema constraints: ge=0, le=1 |

## abundance

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_identity` | `float` | `0.8` | Schema constraints: ge=0, le=1 |
| `min_read_cover` | `float` | `0.5` | A read is assigned to a contig only if >= min_read_cover of it aligns there. Schema constraints: ge=0, le=1 |
| `min_breadth` | `float` | `0.9` | A contig counts as detected if >= min_breadth of its positions have depth >= 1. Schema constraints: ge=0, le=1 |
| `chimera_min_frac` | `float` | `0.2` | Read pieces on two contigs, each >= chimera_min_frac of the read, flag a chimera. Schema constraints: ge=0, le=1 |

## diversity

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `cluster_identity` | `float` | `0.9` | Contigs from all samples are clustered into vOTUs (viral operational taxonomic units): >= cluster_identity nucleotide identity over >= cluster_min_cover of the shorter contig. Set the identity to the species threshold of your virus group. Schema constraints: ge=0, le=1 |
| `cluster_min_cover` | `float` | `0.8` | aligned fraction of the LONGER contig (genome-level) Schema constraints: ge=0, le=1 |
| `min_contig_length` | `int` | `1000` | Shorter contigs (phi29 artifacts, fragments) are not clustered: they bridge genomes that share a small region, e.g. DNA-A and DNA-B through the common region. Schema constraints: ge=1 |
| `exclude_unclassified` | `bool` | `False` | Leave out contigs with no protein tier and no nucleotide species call (host or unidentified DNA that survived depletion would otherwise count as vOTUs). |
| `blanks` | `list[str]` | `[]` | Negative controls (sample names). They are clustered with the samples but left out of alpha/beta diversity; vOTUs also seen in a blank are reported in contamination.tsv. |
| `blank_ratio` | `float` | `10.0` | A sample's vOTU is flagged if its depth is below blank_ratio x the depth in the blank. Schema constraints: gt=0 |

## genbank

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_length` | `int` | `200` | GenBank minimum sequence length Schema constraints: ge=1 |
| `max_n_fraction` | `float` | `0.01` | ambiguous bases tolerated per contig Schema constraints: ge=0, le=1 |
| `min_depth` (consensus) | `float` | `20.0` | Minimum mean read depth across the consensus (distinct from per-base `min_depth` floor). Schema constraints: ge=0 |
| `allowed_tiers` | `list[str]` | `['close', 'related']` | classify tiers eligible for submission |
| `submit_partial` | `bool` | `False` | submit non-circular contigs too? |
| `max_chimeric_fraction` | `float` | `0.5` | chimeric / (assigned + chimeric) reads above this -> review Schema constraints: ge=0, le=1 |
| `origin_motif` | `str &#124; None` | `None` | Circular genomes are rotated so the sequence starts at origin_motif[origin_offset] (either strand is searched). None = keep the assembler's coordinates. begomovirus: motif TAATATTAC, offset 7 (nick site TAATATT^AC). |
| `origin_offset` | `int` | `0` | Schema constraints: ge=0 |
| `origin_max_mismatch` | `int` | `0` | Substitutions tolerated in the motif (consensus errors); >0 can make the match ambiguous. Schema constraints: ge=0 |
| `orient_by_reference` | `bool` | `False` | Orient contigs on the strand of the best reference genome (species step); the motif then places the origin on that strand only, which avoids palindromic double hits. Without a usable motif the contig starts where the reference starts. |
| `min_orf_aa` | `int` | `60` | Schema constraints: ge=1 |
| `protein_refs` | `Path &#124; None` | `None` | CheckV database directory: when set, CheckV runs on each sample's contigs. Contamination and host genes can send a contig to review; its completeness is informational only (it compares with reference genomes and underestimates small circular genomes such as begomovirus DNA-A/B). refs.faa (download-proteins): names the ORFs after the reference proteins instead of "hypothetical protein" and sends genomes with missing or truncated genes (vs the closest reference) to review. |
| `expect_min_aa` | `int` | `100` | reference proteins shorter than this are not required Schema constraints: ge=1 |
| `checkv_db` | `Path &#124; None` | `None` |  |
| `checkv_max_contamination` | `float` | `10.0` | % above this -> review Schema constraints: ge=0, le=100 |
| `metadata` | `dict[str, str]` | `{}` | Source modifiers written into FASTA deflines, e.g. {host: Manihot esculenta, country: ...} |
| `metadata_csv` | `Path &#124; None` | `None` | Optional CSV with a `sample` column; its other columns override `metadata` per sample. |

## variety

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `min_identity` | `float` | `0.8` | Schema constraints: ge=0, le=1 |
| `min_mapq` | `int` | `0` | 0 keeps reads from repeats such as the chloroplast inverted repeat Schema constraints: ge=0, le=255 |
| `min_depth` (per-base) | `int` | `10` | Minimum per-position depth; positions below this are masked as `N` (distinct from mean-depth `min_depth`). Schema constraints: ge=1 |
| `min_alt_frac` | `float` | `0.8` | organelle genomes are treated as homoplasmic Schema constraints: ge=0, le=1 |
| `complete_breadth` | `float` | `0.9` | Coverage is reported PARTIAL if fewer positions than this reach min_depth. Schema constraints: ge=0, le=1 |

## slurm

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `partition` | `str &#124; None` | `None` |  |
| `account` | `str &#124; None` | `None` |  |
| `setup` | `list[str]` | `[]` | Shell lines run before each job, e.g. "module load conda" / "conda activate plantvirome". |
| `default` | `Resources` | `Resources()` |  |
| `steps` | `dict[str, Resources]` | `{}` |  |

## satellite.groups entries

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `reference` | `Path` | `required` | FASTA made by `plantvirome download-refs` for one satellite taxon (e.g. Alphasatellitidae). |
| `species_threshold` | `float &#124; None` | `None` | Nucleotide identity at/above which a contig is the same species as its nearest reference. ICTV (verify the current criteria): alphasatellites 0.88 (Geminialphasatellitinae) or 0.80 (Nanoalphasatellitinae); betasatellites and deltasatellites 0.91. None = report the identity only (satellite_related), no species call. Schema constraints: ge=0, le=1 |
| `min_length` | `int` | `1000` | Contig length window searched against this group (alpha/betasatellites are ~1.3-1.4 kb). Schema constraints: ge=1 |
| `max_length` | `int` | `2000` | Schema constraints: ge=1 |

## slurm.default and slurm.steps entries

| Key | Type | Default | Meaning / constraints |
|---|---|---|---|
| `cpus` | `int` | `4` | Schema constraints: ge=1 |
| `mem_gb` | `int` | `16` | Schema constraints: ge=1 |
| `time` | `str` | `'04:00:00'` |  |

Implementation note: `diversity.cluster_min_cover` is evaluated against the longer contig in `diversity.py` (despite an older comment referring to the shorter contig). Coverage can sum overlapping segments. See [Diversity](../pipeline/diversity.md).

