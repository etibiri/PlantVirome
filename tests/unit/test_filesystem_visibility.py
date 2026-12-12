"""Tests for transaction directory visibility refresh."""

import errno
import json

from pathlib import Path

import pytest

from plantvirome import filesystem_visibility as visibility
from plantvirome import execution

from plantvirome.cache import validate_cache
from plantvirome.config import Config

from plantvirome.execution import execute_step

from plantvirome.filesystem_visibility import (
    FilesystemVisibilityError,
    refresh_directory,
    refresh_transaction_visibility,
)

from plantvirome.locking import (
    LockTimeoutError,
    execution_lock,
)


def make_project(tmp_path):
    """Create a minimal synthetic QC project."""

    sample = tmp_path / "sample01"

    input_dir = sample / "input"
    input_dir.mkdir(parents=True)

    (input_dir / "reads.fastq").write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    cfg = Config()
    cfg.qc.trim_adapters = False
    cfg.provenance.enabled = False

    return sample, cfg


def produce_qc(output):

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-qc-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}\n'
    )


def run_qc(sample, cfg, *, force=False, action=None):

    output = sample / "qc"

    if action is None:
        action = lambda: produce_qc(output)

    return execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
        threads=1,
        force=force,
    )


def test_refresh_existing_directory(tmp_path):

    directory = tmp_path / "qc"
    directory.mkdir()

    (directory / "stats.json").touch()
    (directory / ".cache.json").touch()
    (directory / ".done").touch()

    result = refresh_directory(directory)

    assert result.exists

    assert result.entries == (
        ".cache.json",
        ".done",
        "stats.json",
    )


def test_refresh_empty_directory(tmp_path):

    directory = tmp_path / "qc"
    directory.mkdir()

    result = refresh_directory(directory)

    assert result.exists
    assert result.entries == ()


def test_missing_directory_allowed(tmp_path):

    result = refresh_directory(
        tmp_path / "missing",
        missing_ok=True,
    )

    assert not result.exists
    assert result.entries == ()


def test_missing_directory_rejected(tmp_path):

    with pytest.raises(
        FilesystemVisibilityError,
        match="does not exist",
    ):
        refresh_directory(
            tmp_path / "missing",
            missing_ok=False,
        )


def test_symbolic_link_directory_rejected(tmp_path):

    target = tmp_path / "target"
    target.mkdir()

    link = tmp_path / "link"
    link.symlink_to(
        target,
        target_is_directory=True,
    )

    with pytest.raises(
        FilesystemVisibilityError,
        match="Symbolic link",
    ):
        refresh_directory(link)


def test_regular_file_rejected(tmp_path):

    path = tmp_path / "not-directory"
    path.touch()

    with pytest.raises(
        FilesystemVisibilityError,
        match="Expected a directory",
    ):
        refresh_directory(path)


@pytest.mark.parametrize(
    "error_number",
    [
        errno.EACCES,
        errno.EIO,
        errno.ESTALE,
    ],
)
def test_directory_access_errors(
    tmp_path,
    monkeypatch,
    error_number,
):

    directory = tmp_path / "qc"
    directory.mkdir()

    def fail_scandir(*args, **kwargs):
        raise OSError(
            error_number,
            "Injected filesystem error",
        )

    monkeypatch.setattr(
        visibility.os,
        "scandir",
        fail_scandir,
    )

    with pytest.raises(
        FilesystemVisibilityError,
        match="Cannot enumerate directory",
    ):
        refresh_directory(directory)


def test_refresh_provenance_directory(tmp_path):

    output = tmp_path / "qc"
    history = output / ".provenance"

    history.mkdir(parents=True)

    (history / "attempt.json").touch()

    results = refresh_transaction_visibility(output)

    assert len(results) == 2

    assert results[0].directory == output
    assert results[1].directory == history

    assert ".provenance" in results[0].entries

    assert results[1].entries == (
        "attempt.json",
    )


def test_missing_provenance_directory_allowed(tmp_path):

    output = tmp_path / "qc"
    output.mkdir()

    results = refresh_transaction_visibility(output)

    assert len(results) == 1


def test_symbolic_provenance_directory_rejected(tmp_path):

    output = tmp_path / "qc"
    output.mkdir()

    target = tmp_path / "external-history"
    target.mkdir()

    (output / ".provenance").symlink_to(
        target,
        target_is_directory=True,
    )

    with pytest.raises(FilesystemVisibilityError):

        refresh_transaction_visibility(output)


def test_scientific_directories_not_recursively_scanned(
    tmp_path,
):

    output = tmp_path / "qc"

    nested = output / "scientific-results"
    nested.mkdir(parents=True)

    (nested / "large-result.fasta").touch()

    results = refresh_transaction_visibility(output)

    assert len(results) == 1

    assert results[0].entries == (
        "scientific-results",
    )


def test_refresh_does_not_modify_files(tmp_path):

    output = tmp_path / "qc"
    output.mkdir()

    path = output / ".cache.json"
    path.write_text('{"status": "complete"}\n')

    before = path.stat()
    content = path.read_bytes()

    refresh_transaction_visibility(output)

    after = path.stat()

    assert path.read_bytes() == content

    assert after.st_ino == before.st_ino
    assert after.st_mtime_ns == before.st_mtime_ns
    assert after.st_size == before.st_size


def test_refresh_occurs_before_execution(
    tmp_path,
    monkeypatch,
):

    sample, cfg = make_project(tmp_path)

    calls = []

    original_refresh = (
        execution.refresh_transaction_visibility
    )

    original_execute = (
        execution._execute_step_unlocked
    )

    def refresh_wrapper(*args, **kwargs):

        calls.append("refresh")

        return original_refresh(
            *args,
            **kwargs,
        )

    def execute_wrapper(*args, **kwargs):

        calls.append("execute")

        return original_execute(
            *args,
            **kwargs,
        )

    monkeypatch.setattr(
        execution,
        "refresh_transaction_visibility",
        refresh_wrapper,
    )

    monkeypatch.setattr(
        execution,
        "_execute_step_unlocked",
        execute_wrapper,
    )

    result = run_qc(sample, cfg)

    assert result.executed

    assert calls == [
        "refresh",
        "execute",
    ]


def test_refresh_occurs_under_execution_lock(
    tmp_path,
    monkeypatch,
):

    sample, cfg = make_project(tmp_path)

    original = execution.refresh_transaction_visibility

    calls = []

    def refresh_wrapper(output, **kwargs):

        with pytest.raises(LockTimeoutError):

            with execution_lock(
                output,
                timeout=0,
            ):
                pytest.fail(
                    "Visibility refresh executed without lock"
                )

        calls.append("locked")

        return original(
            output,
            **kwargs,
        )

    monkeypatch.setattr(
        execution,
        "refresh_transaction_visibility",
        refresh_wrapper,
    )

    result = run_qc(sample, cfg)

    assert result.executed
    assert calls == ["locked"]


def test_valid_cache_remains_valid(tmp_path):

    sample, cfg = make_project(tmp_path)

    first = run_qc(sample, cfg)

    assert first.executed

    second = run_qc(sample, cfg)

    assert not second.executed
    assert second.decision.hit
    assert second.status == "skipped_cached"


def test_missing_cache_remains_missing(tmp_path):

    sample, cfg = make_project(tmp_path)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=1,
    )

    assert not decision.hit
    assert not decision.blocking

    assert decision.code == "CACHE_MISSING"


def test_corrupted_cache_remains_invalid(tmp_path):

    sample, cfg = make_project(tmp_path)

    run_qc(sample, cfg)

    cache_path = sample / "qc" / ".cache.json"

    cache_path.write_text(
        "{invalid-json"
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=1,
    )

    assert not decision.hit
    assert decision.code == "CACHE_INVALID"


def test_disabled_cache_execution_preserved(tmp_path):

    sample, cfg = make_project(tmp_path)

    cfg.cache.enabled = False

    first = run_qc(sample, cfg)
    second = run_qc(sample, cfg)

    assert first.executed
    assert second.executed

    assert not (
        sample / "qc" / ".cache.json"
    ).exists()


def test_forced_execution_preserved(tmp_path):

    sample, cfg = make_project(tmp_path)

    first = run_qc(sample, cfg)

    second = run_qc(
        sample,
        cfg,
        force=True,
    )

    assert first.executed
    assert second.executed

    assert second.decision.code == "FORCED"


def test_visibility_error_blocks_cache_validation(
    tmp_path,
    monkeypatch,
):

    sample, cfg = make_project(tmp_path)

    run_qc(sample, cfg)

    def fail_refresh(*args, **kwargs):
        raise FilesystemVisibilityError(
            "Injected visibility failure"
        )

    monkeypatch.setattr(
        visibility,
        "refresh_transaction_visibility",
        fail_refresh,
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=1,
    )

    assert not decision.hit
    assert decision.blocking

    assert (
        decision.code
        == "FILESYSTEM_VISIBILITY_ERROR"
    )


def test_visibility_failure_preserves_committed_cache(
    tmp_path,
    monkeypatch,
):

    sample, cfg = make_project(tmp_path)

    run_qc(sample, cfg)

    output = sample / "qc"

    cache_path = output / ".cache.json"
    done_path = output / ".done"

    previous_cache = cache_path.read_bytes()
    previous_inode = done_path.stat().st_ino

    def fail_refresh(*args, **kwargs):

        raise FilesystemVisibilityError(
            "Injected visibility failure"
        )

    monkeypatch.setattr(
        execution,
        "refresh_transaction_visibility",
        fail_refresh,
    )

    def unexpected_action():

        pytest.fail(
            "Scientific execution must not start"
        )

    with pytest.raises(FilesystemVisibilityError):

        run_qc(
            sample,
            cfg,
            force=True,
            action=unexpected_action,
        )

    assert cache_path.read_bytes() == previous_cache

    assert done_path.is_file()

    assert done_path.stat().st_ino == previous_inode


def test_visibility_refresh_preserves_reconciliation(
    tmp_path,
):

    sample, cfg = make_project(tmp_path)

    run_qc(sample, cfg)

    output = sample / "qc"

    cache_path = output / ".cache.json"

    record = json.loads(cache_path.read_text())

    # Require producer provenance although this transaction
    # was intentionally generated without a provenance observer.
    record["provenance_required"] = True

    cache_path.write_text(
        json.dumps(record)
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        threads=1,
        require_provenance=True,
    )

    assert not decision.hit

    assert decision.code in {
        "PROVENANCE_MISSING",
        "PROVENANCE_INVALID",
        "TRANSACTION_INCOMPLETE",
    }
