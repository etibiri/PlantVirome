"""Transactional validation of conditional Assembly polishing outputs."""

import gzip
import hashlib
import random
import shutil

import pytest

from plantvirome.cache import validate_cache
from plantvirome.config import Config
from plantvirome.doctor import required_tools
from plantvirome.dependencies import configuration_digest
from plantvirome.software_identity import build_software_identity
from plantvirome.steps import assemble


SEED = 2026121501


def write_reads(path, sequence, count=30):

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with gzip.open(path, "wt") as handle:

        for index in range(count):

            offset = (
                index * 97
            ) % len(sequence)

            rotated = (
                sequence[offset:]
                + sequence[:offset]
            )

            read = rotated * 3

            handle.write(
                f"@read_{index:03d}\n"
                f"{read}\n"
                "+\n"
                f"{'I' * len(read)}\n"
            )


def digest(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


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

    sequence = "".join(
        rng.choices("ACGT", k=2700)
    )

    sample = tmp_path / "sample01"

    rca = sample / "rca"
    rca.mkdir(parents=True)

    units = rca / "units.fasta"

    with units.open("w") as handle:

        for index in range(30):

            offset = (
                index * 89
            ) % len(sequence)

            rotated = (
                sequence[offset:]
                + sequence[:offset]
            )

            handle.write(
                f">unit_{index:03d}\n"
                f"{rotated}\n"
            )

    cfg = Config()

    cfg.assemble.method = "units"
    cfg.assemble.min_units = 20
    cfg.assemble.min_cluster_units = 3
    cfg.assemble.polish_rounds = 1
    cfg.assemble.polish_medaka_model = None

    reads = (
        sample
        / "hostdeplete"
        / "reads.nonhost.fastq.gz"
    )

    return cfg, sample, sequence, reads


@pytest.fixture
def polishing_stub(monkeypatch):

    calls = []

    def fake_racon(contigs, *args, **kwargs):

        calls.append(
            tuple(contigs)
        )

        return list(contigs)

    monkeypatch.setattr(
        assemble,
        "racon_polish",
        fake_racon,
    )

    return calls


def test_polishing_disabled_no_prepolish(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    cfg.assemble.polish_rounds = 0

    write_reads(reads, sequence)

    execute(cfg, sample)

    output = sample / "assemble"

    assert (
        output / "contigs.fasta"
    ).is_file()

    assert not (
        output / "contigs.prepolish.fasta"
    ).exists()

    assert polishing_stub == []
    assert decision(cfg, sample).hit


def test_polishing_enabled_creates_prepolish(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    output = sample / "assemble"

    assert len(polishing_stub) == 1

    assert (
        output / "contigs.prepolish.fasta"
    ).is_file()

    assert decision(cfg, sample).hit


def test_polished_assembly_cache_hit(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    output = sample / "assemble"

    paths = (
        output / "contigs.fasta",
        output / "contigs.tsv",
        output / "contigs.prepolish.fasta",
    )

    before = {
        path.name: (
            digest(path),
            path.stat().st_mtime_ns,
        )
        for path in paths
    }

    execute(cfg, sample)

    after = {
        path.name: (
            digest(path),
            path.stat().st_mtime_ns,
        )
        for path in paths
    }

    assert len(polishing_stub) == 1
    assert before == after
    assert decision(cfg, sample).hit


def test_missing_polishing_reads_valid(
    dataset,
    polishing_stub,
):

    cfg, sample, _, reads = dataset

    assert not reads.exists()

    execute(cfg, sample)

    output = sample / "assemble"

    assert (
        output / "contigs.fasta"
    ).is_file()

    assert not (
        output / "contigs.prepolish.fasta"
    ).exists()

    assert polishing_stub == []
    assert decision(cfg, sample).hit


def test_optional_polishing_reads_appear(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    execute(cfg, sample)

    assert decision(cfg, sample).hit

    write_reads(reads, sequence)

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "INPUT_CHANGED"

    execute(cfg, sample)

    assert len(polishing_stub) == 1

    assert (
        sample
        / "assemble"
        / "contigs.prepolish.fasta"
    ).is_file()

    assert decision(cfg, sample).hit


def test_optional_polishing_reads_disappear(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    prepolish = (
        sample
        / "assemble"
        / "contigs.prepolish.fasta"
    )

    assert prepolish.is_file()

    reads.unlink()

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "INPUT_CHANGED"

    execute(cfg, sample)

    assert len(polishing_stub) == 1
    assert not prepolish.exists()
    assert decision(cfg, sample).hit


def test_optional_polishing_reads_changed(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence, count=30)

    execute(cfg, sample)

    write_reads(reads, sequence, count=35)

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "INPUT_CHANGED"

    execute(cfg, sample)

    assert len(polishing_stub) == 2
    assert decision(cfg, sample).hit


def test_missing_prepolish_reconstructed(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    prepolish = (
        sample
        / "assemble"
        / "contigs.prepolish.fasta"
    )

    expected = digest(prepolish)

    prepolish.unlink()

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "OUTPUT_MISSING"

    execute(cfg, sample)

    assert digest(prepolish) == expected
    assert len(polishing_stub) == 2
    assert decision(cfg, sample).hit


def test_modified_prepolish_reconstructed(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    prepolish = (
        sample
        / "assemble"
        / "contigs.prepolish.fasta"
    )

    expected = digest(prepolish)

    prepolish.write_text(
        ">modified\nACGT\n"
    )

    observed = decision(cfg, sample)

    assert not observed.hit
    assert observed.code == "OUTPUT_CHANGED"

    execute(cfg, sample)

    assert digest(prepolish) == expected
    assert decision(cfg, sample).hit


def test_disabling_polishing_removes_prepolish(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    prepolish = (
        sample
        / "assemble"
        / "contigs.prepolish.fasta"
    )

    assert prepolish.is_file()

    modified = cfg.model_copy(deep=True)

    modified.assemble.polish_rounds = 0

    # Disabling Racon changes both configuration and
    # the set of required scientific executables.
    previous_tools = set(
        required_tools(cfg, ["assemble"])
    )

    current_tools = set(
        required_tools(modified, ["assemble"])
    )

    assert previous_tools - current_tools == {"racon"}
    assert not current_tools - previous_tools

    assert (
        configuration_digest("assemble", cfg)
        != configuration_digest("assemble", modified)
    )

    observed = decision(modified, sample)

    # Software identity takes precedence over configuration.
    assert not observed.hit
    assert observed.code == "SOFTWARE_CHANGED"

    execute(modified, sample)

    assert len(polishing_stub) == 1
    assert not prepolish.exists()
    assert decision(modified, sample).hit


def test_empty_assembly_skips_polishing(
    dataset,
    polishing_stub,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    (
        sample / "rca/units.fasta"
    ).write_text(
        ">insufficient\nACGT\n"
    )

    execute(cfg, sample)

    output = sample / "assemble"

    assert (
        output / "contigs.fasta"
    ).read_text() == ""

    assert not (
        output / "contigs.prepolish.fasta"
    ).exists()

    assert polishing_stub == []
    assert decision(cfg, sample).hit


def test_polishing_failure_preserves_quarantine(
    dataset,
    polishing_stub,
    monkeypatch,
):

    cfg, sample, sequence, reads = dataset

    write_reads(reads, sequence)

    execute(cfg, sample)

    output = sample / "assemble"

    before = {
        name: (output / name).read_bytes()
        for name in (
            "contigs.fasta",
            "contigs.tsv",
            "contigs.prepolish.fasta",
        )
    }

    def fail_polishing(*args, **kwargs):

        raise RuntimeError(
            "Injected Racon failure"
        )

    monkeypatch.setattr(
        assemble,
        "racon_polish",
        fail_polishing,
    )

    with pytest.raises(
        RuntimeError,
        match="Injected Racon failure",
    ):

        execute(
            cfg,
            sample,
            force=True,
        )

    attempts = list(
        (output / ".quarantine").glob(
            "attempt-*"
        )
    )

    assert len(attempts) == 1

    for name, expected in before.items():

        assert (
            attempts[0] / name
        ).read_bytes() == expected

    assert not decision(cfg, sample).hit


@pytest.mark.skipif(
    not shutil.which("racon"),
    reason="Racon unavailable",
)
def test_real_racon_transaction(dataset):

    cfg, sample, sequence, reads = dataset

    write_reads(
        reads,
        sequence,
        count=60,
    )

    execute(cfg, sample)

    output = sample / "assemble"

    prepolish = (
        output / "contigs.prepolish.fasta"
    )

    final = output / "contigs.fasta"

    assert prepolish.is_file()
    assert final.is_file()

    before = assemble.read_fasta(prepolish)
    after = assemble.read_fasta(final)

    assert len(before) == 1
    assert len(after) == 1

    polished = next(iter(after.values()))

    assert abs(
        len(polished) - len(sequence)
    ) <= 0.05 * len(sequence)

    assert decision(cfg, sample).hit

    snapshot = {
        path.name: (
            digest(path),
            path.stat().st_mtime_ns,
        )
        for path in (
            prepolish,
            final,
            output / "contigs.tsv",
        )
    }

    execute(cfg, sample)

    for name, expected in snapshot.items():

        path = output / name

        assert (
            digest(path),
            path.stat().st_mtime_ns,
        ) == expected
