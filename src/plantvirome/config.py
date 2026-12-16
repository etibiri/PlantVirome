"""YAML configuration schema. Nothing here is virus- or host-specific."""
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

# Execution order; each name maps to a `plantvirome <name>` subcommand.
STEPS = ["qc", "hostdeplete", "rca", "assemble", "classify", "species", "satellite",
         "abundance", "diversity", "genbank", "variety"]
# Steps that run once for the whole cohort instead of once per sample.
COHORT_STEPS = {"diversity"}


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)


class Host(_Strict):
    name: str = "unspecified"
    # Any mix of nuclear (partial), organelle or transcript FASTA files; may be empty.
    references: list[Path] = []
    # Organelle/marker references used by the optional `variety` step.
    variety_references: list[Path] = []


class QC(_Strict):
    min_length: int = Field(200, ge=1)
    max_length: int | None = Field(None, ge=1)
    min_quality: float = Field(10.0, ge=0)
    # Adapter trimming only; internal-adapter splitting is off (RCA reads have none).
    trim_adapters: bool = True

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.max_length is not None and self.max_length < self.min_length:
            raise ValueError('max_length must be >= min_length')
        return self


class HostDeplete(_Strict):
    # A read is host if alignments to the host panel cover >= min_query_cov of it
    # at >= min_identity. Partial references leave residual host reads by design.
    min_query_cov: float = Field(0.5, ge=0, le=1)
    min_identity: float = Field(0.8, ge=0, le=1)


class RCA(_Strict):
    # Tandem-repeat (concatemer) detection; the period is the genome/unit length.
    # Set min/max period to bracket the genome sizes you expect, not a specific virus.
    min_copies: int = Field(2, ge=2)
    min_period: int = Field(300, ge=1)
    max_period: int = Field(20000, ge=1)
    # A read is "clean" if one repeat region covers >= min_read_cover of it.
    min_read_cover: float = Field(0.8, ge=0, le=1)

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.max_period < self.min_period:
            raise ValueError('max_period must be >= min_period')
        return self


class Assemble(_Strict):
    # units: assemble the RCA unit consensus sequences (default, fast, circular by construction).
    # flye: de novo assembly of the raw reads with Flye --meta (see steps/assemble.py).
    method: Literal["units", "flye"] = "units"
    flye_mode: str = "nano-hq"            # flye --<flye_mode>
    # nonhost: host-depleted reads; qc: all QC'd reads; raw: unfiltered, untrimmed reads (kept by qc);
    # viral: QC'd reads with a DIAMOND hit to databases.viral_protein (also reads labelled host, e.g.
    # endogenous viral elements), then Flye on those only: enriches rare viruses before assembly.
    flye_reads: Literal["nonhost", "qc", "raw", "viral"] = "nonhost"
    flye_viral_evalue: float = Field(1e-5, gt=0)
    # Random subsample of the reads to about this many bases before Flye (None = use all).
    # Concatemers are highly redundant; deep input makes Flye very slow and memory hungry.
    flye_max_bases: int | None = Field(20_000_000, ge=0)
    flye_seed: int = 1
    # Collapse contigs made of tandem copies of the genome (always the case for raw RCA reads).
    flye_collapse_multimers: bool = True
    # Drop Flye contigs below this Flye-reported depth (on the subsampled input): chimeras and
    # mis-joined concatemers sit at 3-10x, real genomes and variants at >= 17x (barcode01, 80 Mb).
    flye_min_coverage: float = Field(15.0, ge=0)
    # Units (one genome copy each, random rotation/strand) join a cluster if they align to
    # the seed unit (written twice, to absorb rotation) at >= min_identity over >= min_cover.
    min_identity: float = Field(0.85, ge=0, le=1)
    min_cover: float = Field(0.9, ge=0, le=1)
    # Clusters with fewer units are noise and are dropped.
    min_cluster_units: int = Field(3, ge=1)
    # Below this many clean units the sample is reported as empty, not an error.
    min_units: int = Field(20, ge=0)
    # Contigs are circular by construction (built from concatemers); this many
    # independent units are required before the circular flag is set.
    circ_min_support: int = Field(3, ge=1)
    # Racon polishing of the final contigs with the host-depleted reads (0 = off).
    # Circular contigs are padded with their own ends so the junction is polished too.
    polish_rounds: int = Field(2, ge=0)
    # Medaka model of the basecaller used, e.g. r1041_e82_400bps_sup_v5.2.0 (None = no Medaka).
    # Runs once after Racon; `medaka tools list_models` shows the installed models.
    polish_medaka_model: str | None = None
    polish_max_bases: int | None = Field(50_000_000, ge=0)   # subsample the reads to about this many bases


class Classify(_Strict):
    # Required in `databases`: viral_protein (DIAMOND .dmnd built with --taxonmap and
    # --taxonnodes) and taxdump (directory with NCBI nodes.dmp / names.dmp).
    evalue: float = Field(1e-5, gt=0)
    sensitivity: str = "sensitive"   # diamond --<sensitivity>
    # Hits within top_pct % of the best bitscore are combined by LCA.
    top_pct: float = Field(10.0, ge=0, le=100)
    # (min protein identity %, label), highest first. Below the last: "unclassified".
    tiers: list[tuple[float, str]] = [(85.0, "close"), (60.0, "related"), (35.0, "distant")]

    @model_validator(mode="after")
    def validate_ranges(self):
        if any(not 0 <= threshold <= 100 for threshold, _ in self.tiers):
            raise ValueError('tier identities must be percentages between 0 and 100')
        return self


class Species(_Strict):
    # Optional nucleotide-level species assignment against reference genomes made by
    # `plantvirome download-refs`. The step is skipped when `reference` is not set.
    reference: Path | None = None
    taxon: str | None = None            # genus name, used to label novel candidates ("<taxon> sp.")
    # Pairwise identity at/above which a contig belongs to the reference's species.
    # Begomovirus DNA-A: 0.91 (ICTV, Brown et al. 2015); check the current ICTV criteria.
    species_threshold: float = Field(0.91, ge=0, le=1)
    strain_threshold: float | None = Field(None, ge=0, le=1)   # begomovirus: 0.94; None = no strain call
    min_cover: float = Field(0.8, ge=0, le=1)              # aligned fraction of the contig for a full comparison
    min_partial_cover: float = Field(0.3, ge=0, le=1)      # below this there is no usable alignment at all
    borderline_margin: float = Field(0.01, ge=0, le=1)     # |identity - threshold| below this is flagged borderline
    # A contig covering less of the reference genome than this is a fragment (defective or
    # subgenomic DNA, or an assembly piece), not a complete genome: caveat partial_genome.
    min_ref_cover: float = Field(0.8, ge=0, le=1)

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.min_partial_cover > self.min_cover:
            raise ValueError('min_partial_cover must be <= min_cover')
        if self.strain_threshold is not None and self.strain_threshold < self.species_threshold:
            raise ValueError('strain_threshold must be >= species_threshold')
        return self


class SatelliteGroup(_Strict):
    # FASTA made by `plantvirome download-refs` for one satellite taxon (e.g. Alphasatellitidae).
    reference: Path
    # Nucleotide identity at/above which a contig is the same species as its nearest reference.
    # ICTV (verify the current criteria): alphasatellites 0.88 (Geminialphasatellitinae) or
    # 0.80 (Nanoalphasatellitinae); betasatellites and deltasatellites 0.91. None = report the
    # identity only (satellite_related), no species call.
    species_threshold: float | None = Field(None, ge=0, le=1)
    # Contig length window searched against this group (alpha/betasatellites are ~1.3-1.4 kb).
    min_length: int = Field(1000, ge=1)
    max_length: int = Field(2000, ge=1)

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.max_length < self.min_length:
            raise ValueError('max_length must be >= min_length')
        return self


class Satellite(_Strict):
    # Optional: {group_name: SatelliteGroup}. The step is skipped when empty.
    groups: dict[str, SatelliteGroup] = {}
    min_cover: float = Field(0.8, ge=0, le=1)
    min_partial_cover: float = Field(0.3, ge=0, le=1)
    min_ref_cover: float = Field(0.8, ge=0, le=1)
    borderline_margin: float = Field(0.01, ge=0, le=1)

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.min_partial_cover > self.min_cover:
            raise ValueError('min_partial_cover must be <= min_cover')
        return self


class Abundance(_Strict):
    min_identity: float = Field(0.8, ge=0, le=1)
    # A read is assigned to a contig only if >= min_read_cover of it aligns there.
    min_read_cover: float = Field(0.5, ge=0, le=1)
    # A contig counts as detected if >= min_breadth of its positions have depth >= 1.
    min_breadth: float = Field(0.9, ge=0, le=1)
    # Read pieces on two contigs, each >= chimera_min_frac of the read, flag a chimera.
    chimera_min_frac: float = Field(0.2, ge=0, le=1)


class Diversity(_Strict):
    # Contigs from all samples are clustered into vOTUs (viral operational taxonomic
    # units): >= cluster_identity nucleotide identity over >= cluster_min_cover of the
    # shorter contig. Set the identity to the species threshold of your virus group.
    cluster_identity: float = Field(0.90, ge=0, le=1)
    cluster_min_cover: float = Field(0.80, ge=0, le=1)      # aligned fraction of the LONGER contig (genome-level)
    # Shorter contigs (phi29 artifacts, fragments) are not clustered: they bridge genomes that
    # share a small region, e.g. DNA-A and DNA-B through the common region.
    min_contig_length: int = Field(1000, ge=1)
    # Leave out contigs with no protein tier and no nucleotide species call (host or
    # unidentified DNA that survived depletion would otherwise count as vOTUs).
    exclude_unclassified: bool = False
    # Negative controls (sample names). They are clustered with the samples but left out of
    # alpha/beta diversity; vOTUs also seen in a blank are reported in contamination.tsv.
    blanks: list[str] = []
    # A sample's vOTU is flagged if its depth is below blank_ratio x the depth in the blank.
    blank_ratio: float = Field(10.0, gt=0)


class GenBank(_Strict):
    min_length: int = Field(200, ge=1)                  # GenBank minimum sequence length
    max_n_fraction: float = Field(0.01, ge=0, le=1)           # ambiguous bases tolerated per contig
    min_depth: float = Field(20.0, ge=0)                # mean read depth needed to trust the consensus
    allowed_tiers: list[str] = ["close", "related"]   # classify tiers eligible for submission
    submit_partial: bool = False           # submit non-circular contigs too?
    max_chimeric_fraction: float = Field(0.5, ge=0, le=1)     # chimeric / (assigned + chimeric) reads above this -> review
    # Circular genomes are rotated so the sequence starts at origin_motif[origin_offset]
    # (either strand is searched). None = keep the assembler's coordinates.
    # begomovirus: motif TAATATTAC, offset 7 (nick site TAATATT^AC).
    origin_motif: str | None = None
    origin_offset: int = Field(0, ge=0)
    # Substitutions tolerated in the motif (consensus errors); >0 can make the match ambiguous.
    origin_max_mismatch: int = Field(0, ge=0)
    # Orient contigs on the strand of the best reference genome (species step); the motif then
    # places the origin on that strand only, which avoids palindromic double hits. Without a
    # usable motif the contig starts where the reference starts.
    orient_by_reference: bool = False
    min_orf_aa: int = Field(60, ge=1)
    # CheckV database directory: when set, CheckV runs on each sample's contigs. Contamination and
    # host genes can send a contig to review; its completeness is informational only (it compares
    # with reference genomes and underestimates small circular genomes such as begomovirus DNA-A/B).
    # refs.faa (download-proteins): names the ORFs after the reference proteins instead of "hypothetical
    # protein" and sends genomes with missing or truncated genes (vs the closest reference) to review.
    protein_refs: Path | None = None
    expect_min_aa: int = Field(100, ge=1)               # reference proteins shorter than this are not required
    checkv_db: Path | None = None
    checkv_max_contamination: float = Field(10.0, ge=0, le=100)   # % above this -> review
    # Source modifiers written into FASTA deflines, e.g. {host: Manihot esculenta, country: ...}
    metadata: dict[str, str] = {}
    # Optional CSV with a `sample` column; its other columns override `metadata` per sample.
    metadata_csv: Path | None = None

    @model_validator(mode="after")
    def validate_ranges(self):
        if self.origin_motif is not None and (not self.origin_motif or self.origin_offset >= len(self.origin_motif)):
            raise ValueError('origin_offset must index a non-empty origin_motif')
        if self.origin_motif is not None and self.origin_max_mismatch > len(self.origin_motif):
            raise ValueError('origin_max_mismatch exceeds motif length')
        return self


class Variety(_Strict):
    min_identity: float = Field(0.8, ge=0, le=1)
    min_mapq: int = Field(0, ge=0, le=255)           # 0 keeps reads from repeats such as the chloroplast inverted repeat
    min_depth: int = Field(10, ge=1)         # positions below this are "uncovered" (N in the consensus)
    min_alt_frac: float = Field(0.8, ge=0, le=1)   # organelle genomes are treated as homoplasmic
    # Coverage is reported PARTIAL if fewer positions than this reach min_depth.
    complete_breadth: float = Field(0.9, ge=0, le=1)


class Resources(_Strict):
    cpus: int = Field(4, ge=1)
    mem_gb: int = Field(16, ge=1)
    time: str = "04:00:00"


class Slurm(_Strict):
    partition: str | None = None
    account: str | None = None
    # Shell lines run before each job, e.g. "module load conda" / "conda activate plantvirome".
    setup: list[str] = []
    default: Resources = Resources()
    steps: dict[str, Resources] = {}

    @model_validator(mode="after")
    def validate_ranges(self):
        if bool(set(self.steps) - set(STEPS)):
            raise ValueError('slurm.steps contains unknown pipeline steps')
        return self


class Cache(_Strict):
    """Smart cache configuration, independent of provenance."""

    enabled: bool = True

    # Fast mode uses metadata, not a content checksum.
    fingerprint_mode: Literal["fast", "sha256"] = "fast"

    # Legacy .done markers cannot establish cache validity.
    legacy_policy: Literal["rebuild", "error"] = "rebuild"

    # Verify retained outputs before accepting a cache hit.
    verify_outputs: bool = True


class Locking(_Strict):
    """Inter-process execution locking configuration."""

    timeout_seconds: float | None = Field(
        default=3600.0,
        ge=0,
    )

    poll_interval_seconds: float = Field(
        default=0.2,
        gt=0,
    )


class Provenance(_Strict):
    enabled: bool = True
    fingerprint_mode: Literal["none", "fast", "sha256"] = "fast"
    record_commands: bool = True
    record_environment: bool = True
    record_inputs: bool = True
    record_outputs: bool = True
    record_databases: bool = True


class Config(_Strict):
    cache: Cache = Cache()
    locking: Locking = Locking()
    provenance: Provenance = Provenance()
    host: Host = Host()
    databases: dict[str, Path] = {}
    qc: QC = QC()
    hostdeplete: HostDeplete = HostDeplete()
    rca: RCA = RCA()
    assemble: Assemble = Assemble()
    classify: Classify = Classify()
    species: Species = Species()
    satellite: Satellite = Satellite()
    abundance: Abundance = Abundance()
    diversity: Diversity = Diversity()
    genbank: GenBank = GenBank()
    variety: Variety = Variety()
    slurm: Slurm = Slurm()
    threads: int = Field(4, ge=1)

    def resources(self, step: str) -> Resources:
        return self.slurm.steps.get(step, self.slurm.default)


def load_config(path: Path | str) -> Config:
    with open(path) as fh:
        data = yaml.safe_load(fh)
    return Config.model_validate({} if data is None else data)


def check_config_paths(cfg: Config, steps: list[str] | None = None) -> list[str]:
    """Check configured input paths, relative to the current working directory.

    If steps are specified, also check that mandatory database keys are present
    for those steps. This includes minimal taxonomy structure checks, not full database integrity or executable validation.
    """
    from .resource_validation import (
        ResourceValidationError,
        validate_reference_file,
        validate_taxdump,
    )

    errors: list[str] = []

    def check(label: str, path: Path, directory: bool = False) -> None:
        valid = path.is_dir() if directory else path.is_file()
        if not valid:
            kind = "directory" if directory else "file"
            errors.append(f"{label}: expected existing {kind}: {path}")

    for i, path in enumerate(cfg.host.references):
        check(f"host.references[{i}]", path)
    for i, path in enumerate(cfg.host.variety_references):
        check(f"host.variety_references[{i}]", path)
    for key, path in cfg.databases.items():
        if key == "taxdump":
            try:
                validate_taxdump(path)
            except ResourceValidationError as exc:
                errors.append(f"databases.taxdump: {exc}")
        elif key == "viral_protein":
            try:
                validate_reference_file(path)
            except ResourceValidationError as exc:
                errors.append(f"databases.viral_protein: {exc}")
        else:
            check(f"databases.{key}", path)
    if cfg.species.reference is not None:
        check("species.reference", cfg.species.reference)
    for name, group in cfg.satellite.groups.items():
        check(f"satellite.groups.{name}.reference", group.reference)
    for name in ("protein_refs", "metadata_csv", "checkv_db"):
        path = getattr(cfg.genbank, name)
        if path is not None:
            check(f"genbank.{name}", path, directory=name == "checkv_db")
    required: set[str] = set()
    if steps is not None and "classify" in steps:
        required.update(("viral_protein", "taxdump"))
    if (steps is None or "assemble" in steps) and cfg.assemble.method == "flye" and cfg.assemble.flye_reads == "viral":
        required.add("viral_protein")
    for key in sorted(required - cfg.databases.keys()):
        errors.append(f"databases.{key}: required for selected analysis")
    return errors
