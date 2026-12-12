"""Tests for persistent transaction metadata reconciliation."""

import json

import pytest

from plantvirome.cache import (
    cache_path,
    done_path,
    validate_cache,
)

from plantvirome.config import Config

from plantvirome.reconciliation import reconcile_transaction

from plantvirome.transactional import transactional


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, data):
    path.write_text(
        json.dumps(data, indent=2)
    )


@pytest.fixture
def project(tmp_path):
    sample = tmp_path / "sample01"

    inputdir = sample / "input"
    inputdir.mkdir(parents=True)

    (inputdir / "reads.fastq").write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    cfg = Config()
    cfg.provenance.record_environment = False

    calls = []

    @transactional("qc")
    def run_qc(cfg, sampledir, force=False):
        calls.append(1)

        output = sampledir / "qc"
        output.mkdir(parents=True, exist_ok=True)

        (output / "reads.qc.fastq.gz").write_bytes(
            b"synthetic-qc-output"
        )

        (output / "stats.json").write_text(
            '{"reads": 1}'
        )

    return cfg, sample, sample / "qc", run_qc, calls


@pytest.fixture
def completed(project):
    cfg, sample, output, run_qc, calls = project

    run_qc(cfg, sample)

    return project


def history_path(output):
    record = read_json(cache_path(output))

    return (
        output
        / ".provenance"
        / f"{record['producer_attempt_id']}.json"
    )


def check(project):
    cfg, sample, output, run_qc, calls = project

    return validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )


def test_complete_transaction(completed):
    assert check(completed).hit


def test_provenance_policy_is_persisted(completed):
    output = completed[2]

    record = read_json(cache_path(output))

    assert record["provenance_required"] is True


def test_missing_history(completed):
    output = completed[2]

    history_path(output).unlink()

    decision = check(completed)

    assert not decision.hit
    assert decision.code == "PROVENANCE_MISSING"


def test_missing_latest_producer(completed):
    output = completed[2]

    (output / "provenance.json").unlink()

    decision = check(completed)

    assert decision.code == "PROVENANCE_MISSING"


def test_corrupted_history(completed):
    output = completed[2]

    history_path(output).write_text(
        "{invalid-json"
    )

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_corrupted_latest_producer(completed):
    output = completed[2]

    (output / "provenance.json").write_text(
        "{invalid-json"
    )

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


@pytest.mark.parametrize(
    "status",
    ["running", "failed", "skipped_cached"],
)
def test_incomplete_producing_attempt(completed, status):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["status"] = status

    write_json(path, record)

    assert check(completed).code == (
        "TRANSACTION_INCOMPLETE"
    )


@pytest.mark.parametrize(
    "state",
    ["running", "validated", "failed"],
)
def test_incomplete_transaction_state(completed, state):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["transaction"]["state"] = state

    write_json(path, record)

    assert check(completed).code == (
        "TRANSACTION_INCOMPLETE"
    )


def test_cache_key_mismatch(completed):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["cache"]["cache_key"] = "invalid-key"

    write_json(path, record)

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_software_identity_mismatch(completed):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["software_identity"] = {
        "revision": "different"
    }

    write_json(path, record)

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_attempt_identifier_mismatch(completed):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["attempt_id"] = "different-attempt"

    write_json(path, record)

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_producer_record_mismatch(completed):
    output = completed[2]

    path = output / "provenance.json"

    record = read_json(path)

    record["attempt_id"] = "different-producer"

    write_json(path, record)

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_completion_not_confirmed(completed):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["done_marker_present"] = False

    write_json(path, record)

    assert check(completed).code == (
        "TRANSACTION_INCOMPLETE"
    )


def test_metadata_failure_triggers_recomputation(completed):
    cfg, sample, output, run_qc, calls = completed

    history_path(output).unlink()

    run_qc(cfg, sample)

    assert len(calls) == 2
    assert check(completed).hit


def test_cached_execution_preserves_valid_producer(completed):
    cfg, sample, output, run_qc, calls = completed

    producer = output / "provenance.json"

    before = producer.read_bytes()

    run_qc(cfg, sample)

    assert len(calls) == 1
    assert producer.read_bytes() == before


def test_reconciliation_is_read_only(completed):
    output = completed[2]

    path = history_path(output)

    record = read_json(path)

    record["status"] = "running"

    write_json(path, record)

    before = {
        p: p.read_bytes()
        for p in (
            path,
            cache_path(output),
            done_path(output),
            output / "provenance.json",
        )
    }

    result = reconcile_transaction(
        output,
        read_json(cache_path(output)),
    )

    assert not result.valid

    assert all(
        p.read_bytes() == content
        for p, content in before.items()
    )


def test_provenance_disabled(project):
    cfg, sample, output, run_qc, calls = project

    cfg.provenance.enabled = False

    run_qc(cfg, sample)
    run_qc(cfg, sample)

    assert len(calls) == 1
    assert check(project).hit

    record = read_json(cache_path(output))

    assert record["provenance_required"] is False

    assert not (output / ".provenance").exists()


def test_required_provenance_cannot_be_bypassed(completed):
    cfg, sample, output, run_qc, calls = completed

    history_path(output).unlink()

    cfg.provenance.enabled = False

    assert check(completed).code == (
        "PROVENANCE_MISSING"
    )


def test_enabling_provenance_triggers_recomputation(project):
    cfg, sample, output, run_qc, calls = project

    cfg.provenance.enabled = False
    run_qc(cfg, sample)

    cfg.provenance.enabled = True
    run_qc(cfg, sample)

    assert len(calls) == 2
    assert check(project).hit

    assert (output / "provenance.json").is_file()


def test_unconfigured_optional_step(tmp_path):
    cfg = Config()
    cfg.provenance.record_environment = False

    sample = tmp_path / "sample01"

    calls = []

    @transactional("species")
    def run_species(cfg, sampledir):
        calls.append(1)

    run_species(cfg, sample)
    run_species(cfg, sample)

    assert len(calls) == 1

    assert validate_cache(
        "species",
        cfg,
        sampledir=sample,
    ).hit

    assert not (
        sample / "species" / "provenance.json"
    ).exists()


def test_missing_done_marker(completed):
    output = completed[2]

    record = read_json(cache_path(output))

    done_path(output).unlink()

    result = reconcile_transaction(
        output,
        record,
    )

    assert not result.valid
    assert result.code == "TRANSACTION_INCOMPLETE"


def test_invalid_producer_path(completed):
    output = completed[2]

    record = read_json(cache_path(output))

    record["producer_attempt_id"] = "../../external"

    result = reconcile_transaction(
        output,
        record,
    )

    assert result.code == "PROVENANCE_INVALID"


def test_symbolic_link_history_rejected(completed):
    output = completed[2]

    path = history_path(output)

    target = output / "external.json"

    path.rename(target)

    path.symlink_to(target)

    assert check(completed).code == (
        "PROVENANCE_INVALID"
    )


def test_invalid_provenance_policy(completed):
    output = completed[2]

    record = read_json(cache_path(output))

    record["provenance_required"] = "yes"

    result = reconcile_transaction(
        output,
        record,
    )

    assert result.code == "PROVENANCE_INVALID"
