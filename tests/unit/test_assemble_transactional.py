"""Scientific and transactional validation of Assembly."""

import hashlib
import os
import random

from pathlib import Path

import pytest

from plantvirome.cache import validate_cache
from plantvirome.config import Config
from plantvirome.software_identity import build_software_identity
from plantvirome.steps import assemble


SEED = 2026121401


def reverse_complement(sequence):
    return sequence.translate(
        str.maketrans("ACGT", "TGCA")
    )[::-1]


def canonical_circle(sequence):

    reverse = reverse_complement(sequence)

    return min(
        min(
            sequence[i:] + sequence[:i]
            for i in range(len(sequence))
        ),
        min(
            reverse[i:] + reverse[:i]
            for i in range(len(reverse))
        ),
    )


def file_digest(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def scientific_snapshot(sample):

    output = sample / "assemble"

    paths = (
        output / "contigs.fasta",
        output / "contigs.tsv",
    )

    return {
        path.name: {
            "sha256": file_digest(path),
            "mtime_ns": path.stat().st_mtime_ns,
            "size": path.stat().st_size,
        }
        for path in paths
    }


def scientific_hashes(sample):

    return {
        name: row["sha256"]
        for name, row in scientific_snapshot(sample).items()
    }


def decision(cfg, sample):

    return validate_cache(
        "assemble",
        cfg,
        sampledir=sample,
        threads=2,
        software_provider=build_software_identity,
        require_provenance=cfg.provenance.enabled,
    )


def execute(cfg, sample, force=False):

    assemble.run_assemble(
        cfg,
        sample,
        threads=2,
        force=force,
    )


@pytest.fixture
def dataset(tmp_path):

    rng = random.Random(SEED)

    sample = tmp_path / "sample01"

    rca = sample / "rca"
    rca.mkdir(parents=True)

    cfg = Config()

    cfg.assemble.method = "units"
    cfg.assemble.min_units = 20
    cfg.assemble.min_cluster_units = 3
    cfg.assemble.min_identity = 0.85
    cfg.assemble.min_cover = 0.90
    cfg.assemble.circ_min_support = 3
    cfg.assemble.polish_rounds = 0
    cfg.assemble.polish_medaka_model = None

    references = {
        "dna_a": "".join(
            rng.choices("ACGT", k=2750)
        ),
        "dna_b": "".join(
            rng.choices("ACGT", k=2700)
        ),
    }

    units = []

    for name, sequence in references.items():

        for index in range(30):

            offset = rng.randrange(len(sequence))

            rotated = (
                sequence[offset:]
                + sequence[:offset]
            )

            if index % 2:
                rotated = reverse_complement(rotated)

            units.append(
                (
                    f"{name}_{index:03d}",
                    rotated,
                )
            )

    rng.shuffle(units)

    with (rca / "units.fasta").open("w") as handle:

        for name, sequence in units:

            handle.write(
                f">{name}\n{sequence}\n"
            )

    return cfg, sample, references


def test_assembly_initial_transaction(dataset):

    cfg, sample, references = dataset

    execute(cfg, sample)

    output = sample / "assemble"

    records = assemble.read_fasta(
        output / "contigs.fasta"
    )

    assert len(records) == 2

    assert {
        canonical_circle(sequence)
        for sequence in records.values()
    } == {
        canonical_circle(sequence)
        for sequence in references.values()
    }

    assert (output / ".done").is_file()
    assert decision(cfg, sample).hit


def test_assembly_cache_hit_preserves_outputs(
    dataset,
    monkeypatch,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    before = scientific_snapshot(sample)

    def unexpected_execution(*args, **kwargs):
        pytest.fail(
            "Scientific assembly executed on cache hit"
        )

    monkeypatch.setattr(
        assemble,
        "cluster_units",
        unexpected_execution,
    )

    execute(cfg, sample)

    assert scientific_snapshot(sample) == before
    assert decision(cfg, sample).hit


def test_assembly_input_change_invalidates_cache(
    dataset,
):

    cfg, sample, references = dataset

    execute(cfg, sample)

    units = sample / "rca/units.fasta"

    with units.open("a") as handle:

        handle.write(
            ">extra_unit\n"
            + references["dna_a"]
            + "\n"
        )

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "INPUT_CHANGED"

    execute(cfg, sample)

    assert decision(cfg, sample).hit


def test_assembly_configuration_change_invalidates_cache(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    modified = cfg.model_copy(deep=True)
    modified.assemble.min_identity = 0.95

    observed = decision(modified, sample)

    assert not observed.hit
    assert observed.code == "CONFIG_CHANGED"

    execute(modified, sample)

    assert decision(modified, sample).hit


def test_units_assembly_independent_of_classify(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    before = scientific_snapshot(sample)

    modified = cfg.model_copy(deep=True)

    modified.classify.sensitivity = (
        "sensitive"
        if cfg.classify.sensitivity != "sensitive"
        else "very-sensitive"
    )

    assert decision(modified, sample).hit

    execute(modified, sample)

    assert scientific_snapshot(sample) == before


def test_units_assembly_independent_of_rca_configuration(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    before = scientific_snapshot(sample)

    modified = cfg.model_copy(deep=True)
    modified.rca.min_read_cover = 0.95

    assert decision(modified, sample).hit

    execute(modified, sample)

    assert scientific_snapshot(sample) == before


def test_assembly_missing_fasta_reconstructed(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    expected = scientific_hashes(sample)

    fasta = sample / "assemble/contigs.fasta"

    fasta.unlink()

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "OUTPUT_MISSING"

    execute(cfg, sample)

    assert scientific_hashes(sample) == expected
    assert decision(cfg, sample).hit


def test_assembly_modified_tsv_reconstructed(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    expected = scientific_hashes(sample)

    tsv = sample / "assemble/contigs.tsv"

    with tsv.open("a") as handle:
        handle.write("unexpected\tdata\n")

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "OUTPUT_CHANGED"

    execute(cfg, sample)

    assert scientific_hashes(sample) == expected
    assert decision(cfg, sample).hit


def test_assembly_forced_recomputation(
    dataset,
    monkeypatch,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    expected = scientific_hashes(sample)

    original = assemble.cluster_units
    calls = 0

    def observed_cluster(*args, **kwargs):

        nonlocal calls

        calls += 1

        return original(*args, **kwargs)

    monkeypatch.setattr(
        assemble,
        "cluster_units",
        observed_cluster,
    )

    execute(cfg, sample, force=True)

    assert calls == 1
    assert scientific_hashes(sample) == expected
    assert decision(cfg, sample).hit


def test_assembly_empty_result_is_cacheable(
    dataset,
    monkeypatch,
):

    cfg, sample, _ = dataset

    units = sample / "rca/units.fasta"

    units.write_text(">short\nACGT\n")

    execute(cfg, sample)

    output = sample / "assemble"

    assert (
        output / "contigs.fasta"
    ).read_text() == ""

    assert (
        output / "contigs.tsv"
    ).read_text() == (
        "contig\tlength\tcoverage\tcircular\tcirc_support\tmulti_tandem\n"
    )

    assert decision(cfg, sample).hit

    before = scientific_snapshot(sample)

    def unexpected_execution(*args, **kwargs):
        pytest.fail(
            "Empty scientific result was recomputed"
        )

    monkeypatch.setattr(
        assemble,
        "read_fasta",
        unexpected_execution,
    )

    execute(cfg, sample)

    assert scientific_snapshot(sample) == before


def test_assembly_owned_directories_cleaned_after_success(
    dataset,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    expected = scientific_hashes(sample)

    output = sample / "assemble"

    flye = output / "flye"
    medaka = output / "medaka"

    flye.mkdir()
    medaka.mkdir()

    (flye / "flye.log").write_text(
        "Interrupted Flye execution"
    )

    (medaka / "medaka.log").write_text(
        "Interrupted Medaka execution"
    )

    prepolish = output / "contigs.prepolish.fasta"

    prepolish.write_text(
        ">obsolete\nACGT\n"
    )

    user_file = output / "user_notes.txt"

    user_file.write_text(
        "Preserve user data"
    )

    execute(cfg, sample, force=True)

    assert not flye.exists()
    assert not medaka.exists()
    assert not prepolish.exists()

    assert user_file.read_text() == (
        "Preserve user data"
    )

    assert not list(
        (output / ".quarantine").glob("attempt-*")
    )

    assert scientific_hashes(sample) == expected
    assert decision(cfg, sample).hit


def test_assembly_failure_preserves_quarantine(
    dataset,
    monkeypatch,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    output = sample / "assemble"

    original_fasta = (
        output / "contigs.fasta"
    ).read_bytes()

    flye = output / "flye"
    flye.mkdir()

    (flye / "flye.log").write_text(
        "Previous interrupted execution"
    )

    def fail_science(*args, **kwargs):

        raise RuntimeError(
            "Injected assembly failure"
        )

    monkeypatch.setattr(
        assemble,
        "cluster_units",
        fail_science,
    )

    with pytest.raises(
        RuntimeError,
        match="Injected assembly failure",
    ):

        execute(cfg, sample, force=True)

    attempts = list(
        (output / ".quarantine").glob("attempt-*")
    )

    assert len(attempts) == 1

    archived = attempts[0]

    assert (
        archived / "contigs.fasta"
    ).read_bytes() == original_fasta

    assert (
        archived / "flye/flye.log"
    ).read_text() == (
        "Previous interrupted execution"
    )

    assert not decision(cfg, sample).hit


def test_assembly_retry_after_failure(
    dataset,
    monkeypatch,
):

    cfg, sample, _ = dataset

    execute(cfg, sample)

    expected = scientific_hashes(sample)

    original = assemble.cluster_units

    def fail_science(*args, **kwargs):
        raise RuntimeError(
            "Injected assembly failure"
        )

    monkeypatch.setattr(
        assemble,
        "cluster_units",
        fail_science,
    )

    with pytest.raises(
        RuntimeError,
        match="Injected assembly failure",
    ):
        execute(cfg, sample, force=True)

    output = sample / "assemble"

    previous = list(
        (output / ".quarantine").glob("attempt-*")
    )

    assert len(previous) == 1

    monkeypatch.setattr(
        assemble,
        "cluster_units",
        original,
    )

    execute(cfg, sample)

    assert scientific_hashes(sample) == expected
    assert decision(cfg, sample).hit

    # Historical failed-attempt evidence must survive.
    assert previous[0].is_dir()

    assert (
        previous[0] / "contigs.fasta"
    ).is_file()


def test_assembly_identical_units_timestamp_change(
    dataset,
):

    cfg, sample, _ = dataset

    cfg.cache.fingerprint_mode = "sha256"

    execute(cfg, sample)

    units = sample / "rca/units.fasta"

    before_hash = file_digest(units)
    before_stat = units.stat()

    before_outputs = scientific_hashes(sample)

    os.utime(
        units,
        ns=(
            before_stat.st_atime_ns,
            before_stat.st_mtime_ns + 2_000_000_000,
        ),
    )

    assert file_digest(units) == before_hash

    assert (
        units.stat().st_mtime_ns
        != before_stat.st_mtime_ns
    )

    observed = decision(cfg, sample)

    print(
        "RCA-OBS-001:",
        observed.code,
    )

    # Current conservative fingerprint policy:
    # a timestamp change invalidates even identical
    # content in SHA-256 mode.
    assert not observed.hit
    assert observed.code == "INPUT_CHANGED"

    execute(cfg, sample)

    assert scientific_hashes(sample) == before_outputs
    assert decision(cfg, sample).hit
