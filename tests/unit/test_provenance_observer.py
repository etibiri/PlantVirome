"""Integration tests for transactional provenance recording."""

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
    execute_step,
)

from plantvirome.provenance import (
    capture_subprocess,
    output_files,
    run_context,
)

from plantvirome.provenance_observer import (
    ProvenanceObserver,
)


# ============================================================
# FIXTURES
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

    cfg = Config()

    cfg.provenance.record_environment = False

    return cfg, sample, reads, output


def produce_qc(output):

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-qc-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}'
    )


def observed_execution(
    cfg,
    sample,
    output,
    *,
    action=None,
    force=False,
):

    observer = ProvenanceObserver(
        "qc",
        cfg,
        sampledir=sample,
        force=force,
    )

    def run_action():

        with observer.capture_commands():

            if action is None:

                produce_qc(output)

            else:

                action()

    result = execute_step(
        "qc",
        cfg,
        run_action,
        sampledir=sample,
        force=force,
        observer=observer,
    )

    return result, observer


def attempts(output):

    return sorted(
        (output / ".provenance").glob(
            "*.json"
        )
    )


def read_json(path):

    return json.loads(
        path.read_text()
    )


# ============================================================
# SUCCESSFUL EXECUTION
# ============================================================

def test_successful_provenance(project):

    cfg, sample, reads, output = project

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert result.status == "success"

    record = read_json(
        output / "provenance.json"
    )

    assert record["status"] == "success"

    assert (
        record["transaction"]["state"]
        == "committed"
    )

    assert record["done_marker_present"]

    assert (
        record["cache"]["decision"]
        == "CACHE_MISSING"
    )


def test_attempt_history_created(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    assert len(attempts(output)) == 1


def test_cache_provenance_attempt_consistency(project):

    cfg, sample, reads, output = project

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    cache = read_json(
        cache_path(output)
    )

    provenance = read_json(
        output / "provenance.json"
    )

    assert (
        cache["producer_attempt_id"]
        == provenance["attempt_id"]
    )

    assert (
        provenance["cache"]["cache_key"]
        == cache["cache_key"]
    )


def test_execution_events_are_recorded(project):

    cfg, sample, reads, output = project

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert [
        event["event_type"]
        for event in observer.record["events"]
    ] == [
        "decision",
        "started",
        "action_completed",
        "validated",
        "committed",
    ]


# ============================================================
# CACHE HITS
# ============================================================

def test_cached_execution_preserves_producer(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    producer = output / "provenance.json"

    before = producer.read_bytes()

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert result.status == "skipped_cached"

    assert (
        observer.record["status"]
        == "skipped_cached"
    )

    assert (
        observer.record["cache"]["decision"]
        == "CACHE_HIT"
    )

    assert producer.read_bytes() == before

    assert len(attempts(output)) == 2


def test_cached_provenance_references_producer(project):

    cfg, sample, reads, output = project

    result, first = observed_execution(
        cfg,
        sample,
        output,
    )

    result, second = observed_execution(
        cfg,
        sample,
        output,
    )

    assert (
        second.record["cache"][
            "producer_attempt_id"
        ]
        == first.record["attempt_id"]
    )


# ============================================================
# INVALIDATION
# ============================================================

def test_configuration_change_is_recorded(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    cfg.qc.min_quality = 15

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert result.executed

    assert (
        observer.record["cache"]["decision"]
        == "CONFIG_CHANGED"
    )


def test_forced_execution_is_recorded(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    result, observer = observed_execution(
        cfg,
        sample,
        output,
        force=True,
    )

    assert (
        observer.record["cache"]["decision"]
        == "FORCED"
    )

    assert observer.record["force"]


# ============================================================
# RESOURCE INVENTORY
# ============================================================

def test_input_inventory(project):

    cfg, sample, reads, output = project

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert len(
        observer.record["inputs"]
    ) == 1

    assert (
        observer.record["inputs"][0]["path"]
        == str(reads.absolute())
    )


def test_output_inventory(project):

    cfg, sample, reads, output = project

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    names = {
        Path(row["path"]).name
        for row in observer.record["outputs"]
    }

    assert names == {
        "reads.qc.fastq.gz",
        "stats.json",
    }


def test_execution_metadata_excluded(tmp_path):

    for filename in (
        ".done",
        ".cache.json",
        ".cache.lock",
        ".execution.lock",
        ".cache-tmp-example",
        ".done-tmp-example",
        ".prov-example",
        "provenance.json",
        "scientific.tsv",
    ):

        (tmp_path / filename).touch()

    history = tmp_path / ".provenance"

    history.mkdir()

    (history / "attempt.json").touch()

    assert output_files(tmp_path) == [
        tmp_path / "scientific.tsv"
    ]


# ============================================================
# COMMAND CAPTURE
# ============================================================

def test_external_command_capture(project):

    cfg, sample, reads, output = project

    def action():

        capture_subprocess(
            [
                sys.executable,
                "-c",
                "print('test')",
            ],
            capture_output=True,
            text=True,
            check=True,
        )

        produce_qc(output)

    result, observer = observed_execution(
        cfg,
        sample,
        output,
        action=action,
    )

    commands = observer.record["commands"]

    assert len(commands) == 1

    assert commands[0]["returncode"] == 0

    assert (
        commands[0]["argv"][0]
        == sys.executable
    )


def test_command_capture_disabled(project):

    cfg, sample, reads, output = project

    cfg.provenance.record_commands = False

    def action():

        capture_subprocess(
            [
                sys.executable,
                "-c",
                "print('test')",
            ],
            capture_output=True,
            text=True,
            check=True,
        )

        produce_qc(output)

    result, observer = observed_execution(
        cfg,
        sample,
        output,
        action=action,
    )

    assert observer.record["commands"] == []


# ============================================================
# GLOBAL RUN IDENTIFIER
# ============================================================

def test_run_context_is_preserved(project):

    cfg, sample, reads, output = project

    with run_context():

        result, first = observed_execution(
            cfg,
            sample,
            output,
        )

        result, second = observed_execution(
            cfg,
            sample,
            output,
            force=True,
        )

    assert (
        first.record["run_id"]
        == second.record["run_id"]
    )

    assert (
        first.record["attempt_id"]
        != second.record["attempt_id"]
    )


# ============================================================
# EXECUTION FAILURE
# ============================================================

def test_failed_attempt_recorded(project):

    cfg, sample, reads, output = project

    def fail():

        raise RuntimeError(
            "Scientific computation failed"
        )

    with pytest.raises(RuntimeError):

        observed_execution(
            cfg,
            sample,
            output,
            action=fail,
        )

    record = read_json(
        attempts(output)[0]
    )

    assert record["status"] == "failed"

    assert (
        record["transaction"]["state"]
        == "failed"
    )

    assert (
        record["error"]["type"]
        == "RuntimeError"
    )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_failed_force_preserves_last_producer(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    producer = output / "provenance.json"

    original = producer.read_bytes()

    def fail():

        raise RuntimeError(
            "Forced execution failed"
        )

    with pytest.raises(RuntimeError):

        observed_execution(
            cfg,
            sample,
            output,
            action=fail,
            force=True,
        )

    assert producer.read_bytes() == original

    assert not cache_path(output).exists()

    assert not done_path(output).exists()


def test_blocked_attempt_recorded(project):

    cfg, sample, reads, output = project

    reads.unlink()

    with pytest.raises(
        ExecutionBlockedError
    ):

        observed_execution(
            cfg,
            sample,
            output,
        )

    record = read_json(
        attempts(output)[0]
    )

    assert record["status"] == "failed"

    assert record["cache"]["blocking"]

    assert (
        record["cache"]["decision"]
        == "NO_INPUT_FILES"
    )


@pytest.mark.parametrize(
    "exception",
    [KeyboardInterrupt, SystemExit],
)
def test_interrupted_attempt_recorded(
    project,
    exception,
):

    cfg, sample, reads, output = project

    def fail():

        raise exception()

    with pytest.raises(exception):

        observed_execution(
            cfg,
            sample,
            output,
            action=fail,
        )

    record = read_json(
        attempts(output)[0]
    )

    assert record["status"] == "failed"

    assert (
        record["error"]["type"]
        == exception.__name__
    )

    assert not done_path(output).exists()


# ============================================================
# PROVENANCE DISABLED
# ============================================================

def test_disabled_provenance(project):

    cfg, sample, reads, output = project

    cfg.provenance.enabled = False

    result, observer = observed_execution(
        cfg,
        sample,
        output,
    )

    assert result.status == "success"

    assert observer.record is None

    assert not (
        output / ".provenance"
    ).exists()

    assert not (
        output / "provenance.json"
    ).exists()

    assert cache_path(output).exists()


# ============================================================
# OPTIONAL STEPS
# ============================================================

def test_unconfigured_step_provenance(tmp_path):

    cfg = Config()

    sample = tmp_path / "sample01"

    observer = ProvenanceObserver(
        "species",
        cfg,
        sampledir=sample,
    )

    result = execute_step(
        "species",
        cfg,
        lambda: None,
        sampledir=sample,
        observer=observer,
    )

    assert (
        result.status
        == "skipped_unconfigured"
    )

    assert (
        observer.record["status"]
        == "skipped_unconfigured"
    )

    assert not (
        sample
        / "species"
        / "provenance.json"
    ).exists()


# ============================================================
# PERSISTENCE FAILURES
# ============================================================

def test_failed_provenance_prevents_commit(
    project,
    monkeypatch,
):

    cfg, sample, reads, output = project

    observer = ProvenanceObserver(
        "qc",
        cfg,
        sampledir=sample,
    )

    original = observer.persist

    def fail_at_validation():

        if (
            observer.record["transaction"]["state"]
            == "validated"
        ):

            raise OSError(
                "Provenance storage unavailable"
            )

        original()

    monkeypatch.setattr(
        observer,
        "persist",
        fail_at_validation,
    )

    with pytest.raises(
        OSError,
        match="Provenance storage unavailable",
    ):

        execute_step(
            "qc",
            cfg,
            lambda: produce_qc(output),
            sampledir=sample,
            observer=observer,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_final_cache_remains_valid(project):

    cfg, sample, reads, output = project

    observed_execution(
        cfg,
        sample,
        output,
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert decision.hit
