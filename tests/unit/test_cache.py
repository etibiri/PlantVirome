"""Unit tests for PlantVirome smart cache."""

import json

from pathlib import Path

import pytest

from plantvirome.config import Config

from plantvirome.cache import (
    CACHE_FILENAME,
    CACHE_SCHEMA_VERSION,
    CacheResourceError,
    build_cache_identity,
    build_cache_record,
    cache_key,
    invalidate_cache,
    load_cache,
    snapshot_databases,
    snapshot_files,
    validate_cache,
    write_cache,
)

from plantvirome.dependencies import step_resources


# ============================================================
# TEST FIXTURES
# ============================================================

@pytest.fixture
def project(tmp_path):

    sample = tmp_path / "sample01"

    inputdir = sample / "input"

    inputdir.mkdir(parents=True)

    reads = inputdir / "reads.fastq"

    reads.write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    output = sample / "qc"

    output.mkdir()

    clean = output / "reads.qc.fastq.gz"

    clean.write_bytes(b"synthetic-output")

    stats = output / "stats.json"

    stats.write_text('{"reads": 1}')

    cfg = Config()

    return cfg, sample, reads, output, clean


def publish_cache(
    cfg,
    sample,
    *,
    step="qc",
    threads=None,
    revision=None,
):

    output = sample / step

    identity = build_cache_identity(
        step,
        cfg,
        sampledir=sample,
        threads=threads,
        implementation_revision=revision,
    )

    resources = step_resources(
        step,
        cfg,
        sampledir=sample,
    )

    record = build_cache_record(
        identity,
        resources,
    )

    write_cache(
        output,
        record,
    )

    (output / ".done").touch()

    return record


# ============================================================
# FILE FINGERPRINTS
# ============================================================

def test_missing_required_file(tmp_path):

    with pytest.raises(CacheResourceError):

        snapshot_files(
            [tmp_path / "missing"],
            "fast",
        )


def test_missing_optional_file(tmp_path):

    rows = snapshot_files(
        [tmp_path / "missing"],
        "fast",
        optional=True,
    )

    assert rows[0]["state"] == "missing"


def test_empty_file_is_valid(tmp_path):

    path = tmp_path / "empty.fasta"

    path.touch()

    rows = snapshot_files(
        [path],
        "fast",
    )

    assert rows[0]["state"] == "present"

    assert rows[0]["size_bytes"] == 0


def test_directory_is_not_regular_input(tmp_path):

    with pytest.raises(CacheResourceError):

        snapshot_files(
            [tmp_path],
            "fast",
        )


def test_missing_database(tmp_path):

    with pytest.raises(CacheResourceError):

        snapshot_databases(
            [tmp_path / "missing.dmnd"],
            "fast",
        )


def test_empty_database_directory(tmp_path):

    with pytest.raises(CacheResourceError):

        snapshot_databases(
            [tmp_path],
            "fast",
        )


def test_database_inventory(tmp_path):

    db = tmp_path / "taxdump"

    db.mkdir()

    (db / "nodes.dmp").write_text("nodes")

    (db / "names.dmp").write_text("names")

    rows = snapshot_databases(
        [db],
        "sha256",
    )

    assert len(rows) == 1

    assert len(rows[0]["files"]) == 2


# ============================================================
# CACHE IDENTITY
# ============================================================

def test_identity_is_deterministic(project):

    cfg, sample, *_ = project

    a = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
    )

    b = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert a == b

    assert cache_key(a) == cache_key(b)


def test_identity_schema_version(project):

    cfg, sample, *_ = project

    identity = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert (
        identity["schema_version"]
        == CACHE_SCHEMA_VERSION
    )


def test_identity_contains_input_fingerprints(project):

    cfg, sample, reads, *_ = project

    identity = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert len(identity["required_inputs"]) == 1

    assert (
        identity["required_inputs"][0]["path"]
        == str(reads.absolute())
    )


# ============================================================
# BASIC CACHE DECISIONS
# ============================================================

def test_first_execution(project):

    cfg, sample, *_ = project

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert not decision.hit

    assert decision.code == "CACHE_MISSING"


def test_valid_cache_hit(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.hit

    assert decision.code == "CACHE_HIT"


def test_cache_disabled(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    cfg.cache.enabled = False

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "CACHE_DISABLED"


def test_force(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        force=True,
    )

    assert decision.code == "FORCED"


def test_legacy_rebuild(project):

    cfg, sample, reads, output, clean = project

    (output / ".done").touch()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "LEGACY_CACHE"

    assert not decision.blocking


def test_legacy_error(project):

    cfg, sample, reads, output, clean = project

    (output / ".done").touch()

    cfg.cache.legacy_policy = "error"

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "LEGACY_ERROR"

    assert decision.blocking


def test_missing_done_marker(project):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    (output / ".done").unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INCOMPLETE"


# ============================================================
# CONFIGURATION INVALIDATION
# ============================================================

def test_quality_change(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    cfg.qc.min_quality = 15

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "CONFIG_CHANGED"


def test_unrelated_configuration_change(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    cfg.classify.evalue = 1e-20

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.hit


def test_provenance_independence(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    cfg.provenance.enabled = False

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.hit


def test_thread_change(project):

    cfg, sample, *_ = project

    publish_cache(
        cfg,
        sample,
        threads=4,
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=8,
    )

    assert decision.code == "CONFIG_CHANGED"


def test_fingerprint_mode_change(project):

    cfg, sample, *_ = project

    publish_cache(cfg, sample)

    cfg.cache.fingerprint_mode = "sha256"

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "MODE_CHANGED"


# ============================================================
# INPUT INVALIDATION
# ============================================================

def test_modified_input(project):

    cfg, sample, reads, *_ = project

    publish_cache(cfg, sample)

    reads.write_text(
        "@read2\nACGT\n+\nIIII\n"
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INPUT_CHANGED"


def test_added_fastq(project):

    cfg, sample, reads, *_ = project

    publish_cache(cfg, sample)

    additional = reads.parent / "extra.fastq"

    additional.write_text(
        "@read2\nAAAA\n+\nIIII\n"
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INPUT_CHANGED"


def test_missing_input(project):

    cfg, sample, reads, *_ = project

    publish_cache(cfg, sample)

    reads.unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        reads=[reads],
    )

    assert decision.code == "INPUT_MISSING"

    assert decision.blocking


def test_empty_input_directory(project):

    cfg, sample, reads, *_ = project

    reads.unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "NO_INPUT_FILES"

    assert decision.blocking


def test_force_does_not_bypass_missing_input(project):

    cfg, sample, reads, *_ = project

    reads.unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        reads=[reads],
        force=True,
    )

    assert decision.code == "INPUT_MISSING"

    assert decision.blocking


def test_sha256_same_size_same_mtime(project):

    import os

    cfg, sample, reads, *_ = project

    cfg.cache.fingerprint_mode = "sha256"

    publish_cache(cfg, sample)

    before = reads.stat()

    original = reads.read_bytes()

    reads.write_bytes(
        original.replace(b"ACGT", b"TGCA")
    )

    os.utime(
        reads,
        ns=(
            before.st_atime_ns,
            before.st_mtime_ns,
        ),
    )

    assert reads.stat().st_size == before.st_size

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INPUT_CHANGED"


# ============================================================
# OUTPUT INVALIDATION
# ============================================================

def test_missing_output(project):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    clean.unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "OUTPUT_MISSING"


def test_modified_output(project):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    clean.write_bytes(
        b"changed-output-content"
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "OUTPUT_CHANGED"


def test_output_presence_always_checked(project):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    cfg.cache.verify_outputs = False

    clean.unlink()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "OUTPUT_MISSING"


# ============================================================
# CACHE INTEGRITY
# ============================================================

@pytest.mark.parametrize(
    "content",
    [
        "{broken-json",
        "[]",
        "null",
    ],
)
def test_corrupt_cache(
    project,
    content,
):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    (output / CACHE_FILENAME).write_text(
        content
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "CACHE_INVALID"


def test_modified_cache_key(project):

    cfg, sample, reads, output, clean = project

    record = publish_cache(cfg, sample)

    record["cache_key"] = "invalid"

    write_cache(output, record)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "CACHE_INVALID"


def test_schema_change(project):

    cfg, sample, reads, output, clean = project

    record = publish_cache(cfg, sample)

    record["schema_version"] = 999

    write_cache(output, record)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "SCHEMA_CHANGED"


def test_incomplete_record(project):

    cfg, sample, reads, output, clean = project

    record = publish_cache(cfg, sample)

    record["status"] = "running"

    write_cache(output, record)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INCOMPLETE"


def test_modified_output_metadata(project):

    cfg, sample, reads, output, clean = project

    record = publish_cache(cfg, sample)

    record["outputs"]["required"] = []

    write_cache(output, record)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "CACHE_INVALID"


# ============================================================
# SOFTWARE INVALIDATION
# ============================================================

def test_software_revision_change(project):

    cfg, sample, *_ = project

    publish_cache(
        cfg,
        sample,
        revision="revision-A",
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        implementation_revision="revision-B",
    )

    assert decision.code == "SOFTWARE_CHANGED"


# ============================================================
# DATABASE INVALIDATION
# ============================================================

def test_database_changed(project):

    cfg, sample, reads, output, clean = project

    reference = sample / "host.fasta"

    reference.write_text(">host\nACGT\n")

    cfg.host.references = [reference]

    out = sample / "hostdeplete"

    out.mkdir()

    for filename in (
        "reads.nonhost.fastq.gz",
        "reads.host.fastq.gz",
        "stats.json",
    ):

        (out / filename).touch()

    publish_cache(
        cfg,
        sample,
        step="hostdeplete",
    )

    reference.write_text(">host\nACGTACGT\n")

    decision = validate_cache(
        "hostdeplete",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "DATABASE_CHANGED"


def test_missing_classification_database(project):

    cfg, sample, *_ = project

    decision = validate_cache(
        "classify",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "DATABASE_MISSING"

    assert decision.blocking


# ============================================================
# OPTIONAL INPUT INVALIDATION
# ============================================================

def test_optional_input_appearance(project):

    cfg, sample, *_ = project

    assembly = sample / "assemble"

    assembly.mkdir()

    (assembly / "contigs.fasta").write_text(
        ">sample01_c1\nACGT\n"
    )

    output = sample / "genbank"

    output.mkdir()

    for filename in (
        "submission.fsa",
        "features.tbl",
        "orfs.faa",
        "annotation.tsv",
        "contigs.qc.tsv",
    ):

        (output / filename).touch()

    publish_cache(
        cfg,
        sample,
        step="genbank",
    )

    species = sample / "species"

    species.mkdir()

    (species / "species.tsv").write_text(
        "contig\tcall\n"
    )

    decision = validate_cache(
        "genbank",
        cfg,
        sampledir=sample,
    )

    assert decision.code == "INPUT_CHANGED"


# ============================================================
# COHORT INVALIDATION
# ============================================================

def test_cohort_membership_change(tmp_path):

    cfg = Config()

    for name in ("s1", "s2"):

        sample = tmp_path / name

        assemble = sample / "assemble"

        abundance = sample / "abundance"

        assemble.mkdir(parents=True)

        abundance.mkdir()

        (assemble / "contigs.fasta").touch()

        (abundance / "abundance.tsv").touch()

    output = tmp_path / "cohort/diversity"

    output.mkdir(parents=True)

    for name in (
        "votu_table.tsv",
        "votus.tsv",
        "alpha.tsv",
    ):

        (output / name).touch()

    identity = build_cache_identity(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1"],
    )

    resources = step_resources(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1"],
    )

    record = build_cache_record(
        identity,
        resources,
    )

    write_cache(
        output,
        record,
    )

    (output / ".done").touch()

    decision = validate_cache(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1", "s2"],
    )

    assert decision.code == "SAMPLES_CHANGED"


# ============================================================
# CACHE STORAGE AND INVALIDATION
# ============================================================

def test_atomic_cache_storage(project):

    cfg, sample, reads, output, clean = project

    record = publish_cache(cfg, sample)

    assert load_cache(output) == record

    assert not list(
        output.glob(".cache-tmp-*")
    )


def test_write_cache_does_not_mark_done(project):

    cfg, sample, reads, output, clean = project

    identity = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
    )

    resources = step_resources(
        "qc",
        cfg,
        sampledir=sample,
    )

    record = build_cache_record(
        identity,
        resources,
    )

    write_cache(output, record)

    assert not (output / ".done").exists()


def test_invalidation_preserves_results(project):

    cfg, sample, reads, output, clean = project

    publish_cache(cfg, sample)

    invalidate_cache(output)

    assert not (output / ".done").exists()

    assert not (output / CACHE_FILENAME).exists()

    assert clean.exists()

    assert (output / "stats.json").exists()


def test_invalidation_is_idempotent(project):

    cfg, sample, reads, output, clean = project

    invalidate_cache(output)

    invalidate_cache(output)

    assert clean.exists()
