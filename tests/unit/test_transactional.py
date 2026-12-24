"""Tests for transactional scientific step instrumentation."""

import inspect
import json
import sys

from pathlib import Path

import pytest

from plantvirome.cache import (
    cache_path,
    done_path,
    validate_cache,
)

from plantvirome.config import Config

from plantvirome.execution import (
    ExecutionBlockedError,
)

from plantvirome.provenance import (
    capture_subprocess,
    run_context,
)

from plantvirome.transactional import transactional


@pytest.fixture
def project(tmp_path):

    sample = tmp_path / "sample01"

    inputdir = sample / "input"
    inputdir.mkdir(parents=True)

    reads = inputdir / "reads.fastq"

    reads.write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    cfg = Config()

    cfg.provenance.record_environment = False

    return cfg, sample, reads


def produce_qc(sampledir):

    output = sampledir / "qc"

    output.mkdir(
        parents=True,
        exist_ok=True,
    )

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}'
    )


def latest_provenance(sampledir):

    return json.loads(
        (
            sampledir
            / "qc"
            / "provenance.json"
        ).read_text()
    )


def make_qc(calls):

    @transactional("qc")
    def run_qc(
        cfg: Config,
        sampledir: Path,
        threads: int,
        reads: list[Path] | None = None,
        force: bool = False,
    ) -> None:

        calls.append({
            "threads": threads,
            "force": force,
        })

        produce_qc(sampledir)

    return run_qc


# ============================================================
# DECORATOR CONTRACT
# ============================================================

def test_unknown_step_rejected():

    with pytest.raises(ValueError):

        transactional("unknown")


def test_function_metadata_preserved():

    run_qc = make_qc([])

    assert run_qc.__name__ == "run_qc"

    assert hasattr(
        run_qc,
        "__wrapped__",
    )


def test_signature_preserved():

    run_qc = make_qc([])

    assert (
        inspect.signature(run_qc)
        == inspect.signature(
            run_qc.__wrapped__
        )
    )


def test_positional_arguments(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(
        cfg,
        sample,
        4,
    )

    assert len(calls) == 1

    assert calls[0]["threads"] == 4


def test_keyword_arguments(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(
        cfg=cfg,
        sampledir=sample,
        threads=8,
        reads=[reads],
    )

    assert calls[0]["threads"] == 8


def test_return_value_preserved(project):

    cfg, sample, reads = project

    @transactional("qc")
    def run_qc(cfg, sampledir):

        produce_qc(sampledir)

        return "computed"

    assert run_qc(
        cfg,
        sample,
    ) == "computed"


# ============================================================
# SMART CACHE
# ============================================================

def test_decorator_creates_cache(project):

    cfg, sample, reads = project

    run_qc = make_qc([])

    run_qc(cfg, sample, 4)

    output = sample / "qc"

    assert cache_path(output).is_file()

    assert done_path(output).is_file()

    assert validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=4,
    ).hit


def test_cache_hit_skips_scientific_function(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    run_qc(cfg, sample, 4)

    assert len(calls) == 1


def test_force_executes_scientific_function(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    run_qc(
        cfg,
        sample,
        4,
        force=True,
    )

    assert len(calls) == 2

    assert calls[-1]["force"] is True


def test_configuration_change_reexecutes(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    cfg.qc.min_quality = 15

    run_qc(cfg, sample, 4)

    assert len(calls) == 2


def test_thread_change_reexecutes(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    run_qc(cfg, sample, 8)

    assert len(calls) == 2


def test_input_change_reexecutes(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    reads.write_text(
        "@read2\nACGT\n+\nIIII\n"
    )

    run_qc(cfg, sample, 4)

    assert len(calls) == 2


def test_missing_output_reexecutes(project):

    cfg, sample, reads = project

    calls = []

    run_qc = make_qc(calls)

    run_qc(cfg, sample, 4)

    (
        sample
        / "qc"
        / "reads.qc.fastq.gz"
    ).unlink()

    run_qc(cfg, sample, 4)

    assert len(calls) == 2


# ============================================================
# PROVENANCE
# ============================================================

def test_decorator_records_provenance(project):

    cfg, sample, reads = project

    run_qc = make_qc([])

    run_qc(cfg, sample, 4)

    record = latest_provenance(sample)

    assert record["status"] == "success"

    assert (
        record["effective_configuration"]["threads"]
        == 4
    )

    assert (
        record["cache"]["decision"]
        == "CACHE_MISSING"
    )


def test_decorator_captures_commands(project):

    cfg, sample, reads = project

    @transactional("qc")
    def run_qc(cfg, sampledir, threads):

        capture_subprocess(
            [
                sys.executable,
                "-c",
                "print('transactional-test')",
            ],
            capture_output=True,
            text=True,
            check=True,
        )

        produce_qc(sampledir)

    run_qc(
        cfg,
        sample,
        4,
    )

    record = latest_provenance(sample)

    assert len(record["commands"]) == 1

    assert record["commands"][0]["returncode"] == 0


def test_cached_attempt_preserves_producer(project):

    cfg, sample, reads = project

    run_qc = make_qc([])

    run_qc(cfg, sample, 4)

    producer = sample / "qc/provenance.json"

    original = producer.read_bytes()

    run_qc(cfg, sample, 4)

    assert producer.read_bytes() == original

    history = list(
        (
            sample / "qc/.provenance"
        ).glob("*.json")
    )

    assert len(history) == 2


def test_global_run_context(project):

    cfg, sample, reads = project

    run_qc = make_qc([])

    with run_context():

        run_qc(
            cfg,
            sample,
            4,
        )

        first = latest_provenance(sample)

        run_qc(
            cfg,
            sample,
            4,
            force=True,
        )

        second = latest_provenance(sample)

    assert (
        first["run_id"]
        == second["run_id"]
    )

    assert (
        first["attempt_id"]
        != second["attempt_id"]
    )


def test_provenance_disabled(project):

    cfg, sample, reads = project

    cfg.provenance.enabled = False

    run_qc = make_qc([])

    run_qc(cfg, sample, 4)

    output = sample / "qc"

    assert cache_path(output).exists()

    assert done_path(output).exists()

    assert not (
        output / "provenance.json"
    ).exists()


# ============================================================
# FAILED EXECUTION
# ============================================================

def test_scientific_failure_invalidates_cache(project):

    cfg, sample, reads = project

    @transactional("qc")
    def run_qc(cfg, sampledir, threads):

        produce_qc(sampledir)

        raise RuntimeError(
            "Scientific failure"
        )

    with pytest.raises(
        RuntimeError,
        match="Scientific failure",
    ):

        run_qc(
            cfg,
            sample,
            4,
        )

    output = sample / "qc"

    assert not cache_path(output).exists()

    assert not done_path(output).exists()


def test_missing_input_blocks_function(project):

    cfg, sample, reads = project

    reads.unlink()

    calls = []

    run_qc = make_qc(calls)

    with pytest.raises(ExecutionBlockedError):

        run_qc(
            cfg,
            sample,
            4,
        )

    assert calls == []


# ============================================================
# OPTIONAL STEPS
# ============================================================

def test_unconfigured_optional_step(tmp_path):

    cfg = Config()

    sample = tmp_path / "sample01"

    @transactional("species")
    def run_species(cfg, sampledir):

        return None

    run_species(
        cfg,
        sample,
    )

    output = sample / "species"

    assert done_path(output).exists()

    history = list(
        (output / ".provenance").glob(
            "*.json"
        )
    )

    assert len(history) == 1

    record = json.loads(
        history[0].read_text()
    )

    assert (
        record["status"]
        == "skipped_unconfigured"
    )


# ============================================================
# DISABLED CACHE
# ============================================================

def test_disabled_cache_reexecutes(project):

    cfg, sample, reads = project

    cfg.cache.enabled = False

    calls = []

    run_qc = make_qc(calls)

    run_qc(
        cfg,
        sample,
        4,
    )

    run_qc(
        cfg,
        sample,
        4,
    )

    assert len(calls) == 2

    assert not cache_path(
        sample / "qc"
    ).exists()


def test_cached_step_logs_skip(project, caplog):
    """A step served from the cache must say so (it used to be silent)."""
    cfg, sample, reads = project
    run_qc = make_qc([])
    run_qc(cfg, sample, 4)
    with caplog.at_level("INFO", logger="plantvirome"):
        run_qc(cfg, sample, 4)
    hits = [r for r in caplog.records if r.getMessage() == "qc skipped (done)"]
    assert len(hits) == 1 and hits[0].fields == {"sample": "sample01"}
    caplog.clear()
    with caplog.at_level("INFO", logger="plantvirome"):
        run_qc(cfg, sample, 4, force=True)
    assert not [r for r in caplog.records if "skipped" in r.getMessage()]
