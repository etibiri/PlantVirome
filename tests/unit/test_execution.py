"""Tests for PlantVirome transactional execution."""

from pathlib import Path

import pytest

from plantvirome.cache import (
    CacheError,
    cache_path,
    done_path,
    validate_cache,
)

from plantvirome.config import Config

from plantvirome.execution import (
    ExecutionError,
    ExecutionBlockedError,
    InputChangedError,
    OutputValidationError,
    execute_step,
    publish_done,
)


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

    return cfg, sample, reads, output


def produce_qc(output: Path):

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-qc-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}'
    )


# ============================================================
# SUCCESSFUL EXECUTION
# ============================================================

def test_successful_execution(project):

    cfg, sample, reads, output = project

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    assert result.status == "success"

    assert result.executed

    assert result.decision.code == "CACHE_MISSING"

    assert cache_path(output).is_file()

    assert done_path(output).is_file()

    assert result.cache_record is not None

    assert validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    ).hit


def test_cache_hit_does_not_execute_action(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def forbidden_action():

        raise AssertionError(
            "Cached action must not execute"
        )

    result = execute_step(
        "qc",
        cfg,
        forbidden_action,
        sampledir=sample,
    )

    assert result.status == "skipped_cached"

    assert not result.executed

    assert result.decision.hit


def test_force_executes_action(project):

    cfg, sample, reads, output = project

    calls = []

    def action():

        calls.append("executed")

        produce_qc(output)

    execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
    )

    result = execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
        force=True,
    )

    assert calls == [
        "executed",
        "executed",
    ]

    assert result.decision.code == "FORCED"


# ============================================================
# MARKER INVALIDATION
# ============================================================

def test_old_markers_removed_before_action(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def action():

        assert not done_path(output).exists()

        assert not cache_path(output).exists()

        produce_qc(output)

    execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
        force=True,
    )

    assert done_path(output).exists()

    assert cache_path(output).exists()


def test_action_cannot_publish_done_early(project):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        done_path(output).touch()

    with pytest.raises(
        ExecutionError,
        match="published .done",
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


# ============================================================
# FAILED EXECUTION
# ============================================================

def test_failed_execution(project):

    cfg, sample, reads, output = project

    def action():

        raise RuntimeError("simulated failure")

    with pytest.raises(
        RuntimeError,
        match="simulated failure",
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_failed_forced_execution(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def action():

        (output / "reads.qc.fastq.gz").write_bytes(
            b"partial-output"
        )

        raise RuntimeError(
            "external tool failed"
        )

    with pytest.raises(RuntimeError):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
            force=True,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()

    assert (
        output / "reads.qc.fastq.gz"
    ).exists()

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
    )

    assert not decision.hit


@pytest.mark.parametrize(
    "exception",
    [KeyboardInterrupt, SystemExit],
)
def test_interrupted_execution(project, exception):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        raise exception()

    with pytest.raises(exception):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


# ============================================================
# BLOCKING RESOURCE ERRORS
# ============================================================

def test_missing_input_blocks_action(project):

    cfg, sample, reads, output = project

    reads.unlink()

    def action():

        raise AssertionError(
            "Action must not run"
        )

    with pytest.raises(
        ExecutionBlockedError,
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )


# ============================================================
# INPUT STABILITY
# ============================================================

def test_input_changed_during_execution(project):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        reads.write_text(
            "@changed\nACGT\n+\nIIII\n"
        )

    with pytest.raises(
        InputChangedError,
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_configuration_changed_during_execution(project):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        cfg.qc.min_quality = 20

    with pytest.raises(
        InputChangedError,
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_unrelated_configuration_change(project):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        cfg.classify.evalue = 1e-20

    result = execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
    )

    assert result.status == "success"


def test_input_added_during_execution(project):

    cfg, sample, reads, output = project

    def action():

        produce_qc(output)

        (reads.parent / "new.fastq").write_text(
            "@read2\nACGT\n+\nIIII\n"
        )

    with pytest.raises(
        InputChangedError,
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()


# ============================================================
# OUTPUT VALIDATION
# ============================================================

def test_missing_output_prevents_commit(project):

    cfg, sample, reads, output = project

    def action():

        (output / "stats.json").write_text("{}")

    with pytest.raises(
        OutputValidationError,
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_cache_publication_failure(
    project,
    monkeypatch,
):

    cfg, sample, reads, output = project

    def fail(*args, **kwargs):

        raise OSError("simulated filesystem error")

    monkeypatch.setattr(
        "plantvirome.execution.write_cache",
        fail,
    )

    with pytest.raises(OSError):

        execute_step(
            "qc",
            cfg,
            lambda: produce_qc(output),
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_done_publication_failure(
    project,
    monkeypatch,
):

    cfg, sample, reads, output = project

    def fail(*args, **kwargs):

        raise OSError("marker publication failed")

    monkeypatch.setattr(
        "plantvirome.execution.publish_done",
        fail,
    )

    with pytest.raises(OSError):

        execute_step(
            "qc",
            cfg,
            lambda: produce_qc(output),
            sampledir=sample,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


def test_cache_is_published_before_done(
    project,
    monkeypatch,
):

    cfg, sample, reads, output = project

    original = publish_done

    def check_order(directory):

        assert cache_path(directory).exists()

        assert not done_path(directory).exists()

        return original(directory)

    monkeypatch.setattr(
        "plantvirome.execution.publish_done",
        check_order,
    )

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )


# ============================================================
# CACHE DISABLED
# ============================================================

def test_cache_disabled_execution(project):

    cfg, sample, reads, output = project

    cfg.cache.enabled = False

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    assert result.executed

    assert result.status == "success"

    assert result.decision.code == "CACHE_DISABLED"

    assert result.cache_record is None

    assert done_path(output).exists()

    assert not cache_path(output).exists()


def test_cache_disabled_reexecutes(project):

    cfg, sample, reads, output = project

    cfg.cache.enabled = False

    calls = []

    def action():

        calls.append(1)

        produce_qc(output)

    for _ in range(2):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
        )

    assert len(calls) == 2


# ============================================================
# OPTIONAL STEPS
# ============================================================

def test_unconfigured_step(tmp_path):

    cfg = Config()

    sample = tmp_path / "sample01"

    result = execute_step(
        "species",
        cfg,
        lambda: None,
        sampledir=sample,
    )

    assert result.status == "skipped_unconfigured"

    assert done_path(
        sample / "species"
    ).exists()


# ============================================================
# PROVENANCE INDEPENDENCE
# ============================================================

def test_provenance_disabled(project):

    cfg, sample, reads, output = project

    cfg.provenance.enabled = False

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    assert result.status == "success"

    assert cache_path(output).exists()


# ============================================================
# ATOMIC MARKER
# ============================================================

def test_atomic_completion_marker(tmp_path):

    marker = publish_done(tmp_path)

    assert marker.is_file()

    assert marker.name == ".done"

    assert not list(
        tmp_path.glob(".done-tmp-*")
    )


# ============================================================
# EXECUTION OBSERVERS
# ============================================================

def test_success_event_sequence(project):

    cfg, sample, reads, output = project

    events = []

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        observer=events.append,
    )

    assert [
        event.event_type.value
        for event in events
    ] == [
        "decision",
        "started",
        "action_completed",
        "validated",
        "committed",
    ]


def test_cached_event_sequence(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    events = []

    execute_step(
        "qc",
        cfg,
        lambda: pytest.fail(
            "Cached action executed"
        ),
        sampledir=sample,
        observer=events.append,
    )

    assert [
        event.event_type.value
        for event in events
    ] == [
        "decision",
        "skipped",
    ]


def test_failed_event_sequence(project):

    cfg, sample, reads, output = project

    events = []

    def fail():

        raise RuntimeError(
            "Scientific action failed"
        )

    with pytest.raises(RuntimeError):

        execute_step(
            "qc",
            cfg,
            fail,
            sampledir=sample,
            observer=events.append,
        )

    assert [
        event.event_type.value
        for event in events
    ] == [
        "decision",
        "started",
        "failed",
    ]


def test_blocked_event_sequence(project):

    cfg, sample, reads, output = project

    reads.unlink()

    events = []

    with pytest.raises(ExecutionBlockedError):

        execute_step(
            "qc",
            cfg,
            lambda: pytest.fail(
                "Blocked action executed"
            ),
            sampledir=sample,
            observer=events.append,
        )

    assert [
        event.event_type.value
        for event in events
    ] == [
        "decision",
        "failed",
    ]


def test_attempt_id_consistency(project):

    cfg, sample, reads, output = project

    events = []

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        observer=events.append,
        producer_attempt_id="attempt-test",
    )

    assert all(
        event.attempt_id == "attempt-test"
        for event in events
    )

    assert (
        result.cache_record[
            "producer_attempt_id"
        ]
        == "attempt-test"
    )


def test_automatic_attempt_identifier(project):

    cfg, sample, reads, output = project

    events = []

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        observer=events.append,
    )

    ids = {
        event.attempt_id
        for event in events
    }

    assert len(ids) == 1

    assert (
        result.cache_record[
            "producer_attempt_id"
        ]
        in ids
    )


def test_validated_event_precedes_publication(project):

    cfg, sample, reads, output = project

    def observer(event):

        if event.event_type.value == "validated":

            assert not cache_path(output).exists()

            assert not done_path(output).exists()

        elif event.event_type.value == "committed":

            assert cache_path(output).exists()

            assert done_path(output).exists()

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        observer=observer,
    )


def test_observer_failure_prevents_commit(project):

    cfg, sample, reads, output = project

    def observer(event):

        if event.event_type.value == "validated":

            raise OSError(
                "Provenance finalization failed"
            )

    with pytest.raises(
        OSError,
        match="Provenance finalization failed",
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


def test_failed_observer_preserves_original_error(project):

    cfg, sample, reads, output = project

    def observer(event):

        if event.event_type.value == "failed":

            raise OSError(
                "Cannot report failure"
            )

    def action():

        raise RuntimeError(
            "Original scientific error"
        )

    with pytest.raises(
        RuntimeError,
        match="Original scientific error",
    ):

        execute_step(
            "qc",
            cfg,
            action,
            sampledir=sample,
            observer=observer,
        )


def test_committed_event_failure_invalidates_cache(project):

    cfg, sample, reads, output = project

    def observer(event):

        if event.event_type.value == "committed":

            raise OSError(
                "Observer commit failed"
            )

    with pytest.raises(OSError):

        execute_step(
            "qc",
            cfg,
            lambda: produce_qc(output),
            sampledir=sample,
            observer=observer,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()


# ============================================================
# STALE OUTPUT PROTECTION
# ============================================================

def test_stale_output_cannot_satisfy_new_execution(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def incomplete_action():

        # The new computation does not produce the FASTQ.
        (output / "stats.json").write_text("{}")

    with pytest.raises(OutputValidationError):

        execute_step(
            "qc",
            cfg,
            incomplete_action,
            sampledir=sample,
            force=True,
        )

    assert not done_path(output).exists()

    assert not cache_path(output).exists()

    assert not (
        output / "reads.qc.fastq.gz"
    ).exists()

    archived = list(
        (output / ".quarantine").glob(
            "attempt-*/reads.qc.fastq.gz"
        )
    )

    assert len(archived) == 1

    assert archived[0].read_bytes() == (
        b"synthetic-qc-output"
    )


def test_old_outputs_absent_before_recomputation(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def action():

        assert not (
            output / "reads.qc.fastq.gz"
        ).exists()

        assert not (
            output / "stats.json"
        ).exists()

        produce_qc(output)

    execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
        force=True,
    )

    assert done_path(output).exists()

    assert cache_path(output).exists()


def test_successful_execution_cleans_quarantine(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        force=True,
    )

    assert not (
        output / ".quarantine"
    ).exists()


def test_failed_execution_retains_quarantine(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    def fail():

        raise RuntimeError(
            "Simulated computation failure"
        )

    with pytest.raises(RuntimeError):

        execute_step(
            "qc",
            cfg,
            fail,
            sampledir=sample,
            force=True,
        )

    assert list(
        (output / ".quarantine").glob(
            "attempt-*/reads.qc.fastq.gz"
        )
    )

    assert not done_path(output).exists()


def test_cache_hit_does_not_quarantine_outputs(project):

    cfg, sample, reads, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    result = execute_step(
        "qc",
        cfg,
        lambda: pytest.fail(
            "Cached action should not run"
        ),
        sampledir=sample,
    )

    assert result.decision.hit

    assert not (
        output / ".quarantine"
    ).exists()

    assert (
        output / "reads.qc.fastq.gz"
    ).exists()


def test_obsolete_raw_reads_removed(project):

    cfg, sample, reads, output = project

    cfg.assemble.method = "flye"

    cfg.assemble.flye_reads = "raw"

    def initial_action():

        produce_qc(output)

        (output / "raw.fastq.gz").write_bytes(
            b"raw-reads"
        )

    execute_step(
        "qc",
        cfg,
        initial_action,
        sampledir=sample,
    )

    assert (
        output / "raw.fastq.gz"
    ).exists()

    cfg.assemble.method = "units"

    result = execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    assert result.decision.code == "CONFIG_CHANGED"

    assert not (
        output / "raw.fastq.gz"
    ).exists()

    assert done_path(output).exists()


def test_user_files_survive_transaction(project):

    cfg, sample, reads, output = project

    user_file = output / "research_notes.txt"

    user_file.write_text(
        "Do not remove"
    )

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
        force=True,
    )

    assert user_file.read_text() == (
        "Do not remove"
    )
