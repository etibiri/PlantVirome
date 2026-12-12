"""Multiprocess integration tests for transactional execution."""

import json
import multiprocessing as mp
import time

from pathlib import Path

import pytest

from plantvirome.cache import (
    cache_path,
    done_path,
    validate_cache,
)

from plantvirome.config import Config

from plantvirome.execution import execute_step

from plantvirome.locking import (
    LockTimeoutError,
    execution_lock,
)

from plantvirome.transactional import transactional


@pytest.fixture
def project(tmp_path):
    sample = tmp_path / "sample01"

    inputdir = sample / "input"
    inputdir.mkdir(parents=True)

    (inputdir / "reads.fastq").write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    return sample


def produce_qc(output):
    output.mkdir(
        parents=True,
        exist_ok=True,
    )

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-qc-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}'
    )


def concurrent_worker(
    directory,
    barrier,
    queue,
    force=False,
    cache_enabled=True,
):
    sample = Path(directory)
    output = sample / "qc"

    cfg = Config()

    cfg.cache.enabled = cache_enabled
    cfg.provenance.record_environment = False

    cfg.locking.timeout_seconds = 15
    cfg.locking.poll_interval_seconds = 0.02

    calls = []

    @transactional("qc")
    def run_qc(
        cfg,
        sampledir,
        force=False,
    ):
        calls.append(1)

        time.sleep(0.25)

        produce_qc(output)

    try:
        barrier.wait(timeout=15)

        run_qc(
            cfg,
            sample,
            force=force,
        )

        queue.put({
            "ok": True,
            "executed": len(calls),
        })

    except BaseException as exc:
        queue.put({
            "ok": False,
            "error": repr(exc),
        })

        raise


def run_workers(
    sample,
    count=2,
    *,
    force=False,
    cache_enabled=True,
):
    context = mp.get_context("spawn")

    barrier = context.Barrier(count)

    queue = context.Queue()

    processes = [
        context.Process(
            target=concurrent_worker,
            args=(
                str(sample),
                barrier,
                queue,
                force,
                cache_enabled,
            ),
        )
        for _ in range(count)
    ]

    try:
        for process in processes:
            process.start()

        results = [
            queue.get(timeout=30)
            for _ in processes
        ]

        for process in processes:
            process.join(timeout=10)
            assert process.exitcode == 0

        assert all(
            row["ok"]
            for row in results
        ), results

        return results

    finally:
        for process in processes:

            if process.pid is not None:

                if process.is_alive():
                    process.kill()

                process.join(timeout=5)
                process.close()

        queue.close()
        queue.join_thread()


def provenance_records(output):
    return [
        json.loads(path.read_text())
        for path in (
            output / ".provenance"
        ).glob("*.json")
    ]


# ============================================================
# CONCURRENT CACHE USAGE
# ============================================================

def test_two_workers_execute_science_once(project):
    results = run_workers(project)

    assert sum(
        row["executed"]
        for row in results
    ) == 1

    output = project / "qc"

    records = provenance_records(output)

    assert sorted(
        row["status"]
        for row in records
    ) == [
        "skipped_cached",
        "success",
    ]

    assert cache_path(output).is_file()
    assert done_path(output).is_file()

    assert validate_cache(
        "qc",
        Config(),
        sampledir=project,
    ).hit


def test_three_workers_execute_science_once(project):
    results = run_workers(
        project,
        count=3,
    )

    assert sum(
        row["executed"]
        for row in results
    ) == 1

    records = provenance_records(
        project / "qc"
    )

    statuses = [
        row["status"]
        for row in records
    ]

    assert statuses.count("success") == 1
    assert statuses.count("skipped_cached") == 2


def test_forced_workers_execute_sequentially(project):
    results = run_workers(
        project,
        force=True,
    )

    assert sum(
        row["executed"]
        for row in results
    ) == 2

    records = provenance_records(
        project / "qc"
    )

    assert len(records) == 2

    assert all(
        row["status"] == "success"
        for row in records
    )

    ordered = sorted(
        records,
        key=lambda row: row["started_at"],
    )

    assert (
        ordered[0]["finished_at"]
        <= ordered[1]["started_at"]
    )


def test_disabled_cache_still_serializes_execution(project):
    results = run_workers(
        project,
        cache_enabled=False,
    )

    assert sum(
        row["executed"]
        for row in results
    ) == 2

    output = project / "qc"

    assert not cache_path(output).exists()
    assert done_path(output).exists()

    records = provenance_records(output)

    ordered = sorted(
        records,
        key=lambda row: row["started_at"],
    )

    assert len(ordered) == 2

    assert (
        ordered[0]["finished_at"]
        <= ordered[1]["started_at"]
    )


# ============================================================
# TRANSACTION LOCK SCOPE
# ============================================================

def test_lock_is_held_during_scientific_action(project):
    cfg = Config()

    output = project / "qc"

    def action():
        with pytest.raises(LockTimeoutError):
            with execution_lock(
                output,
                timeout=0,
            ):
                pytest.fail("Execution lock was not held")

        produce_qc(output)

    result = execute_step(
        "qc",
        cfg,
        action,
        sampledir=project,
    )

    assert result.executed


def test_lock_is_held_during_cache_decision(project):
    cfg = Config()

    output = project / "qc"

    def observer(event):
        if event.event_type.value == "decision":

            with pytest.raises(LockTimeoutError):
                with execution_lock(
                    output,
                    timeout=0,
                ):
                    pytest.fail("Cache decision was not protected")

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=project,
        observer=observer,
    )


def test_lock_is_held_during_commit(project):
    cfg = Config()

    output = project / "qc"

    def observer(event):
        if event.event_type.value == "committed":

            with pytest.raises(LockTimeoutError):
                with execution_lock(
                    output,
                    timeout=0,
                ):
                    pytest.fail("Commit was not protected")

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=project,
        observer=observer,
    )


def test_execution_failure_releases_lock(project):
    cfg = Config()

    output = project / "qc"

    def fail():
        raise RuntimeError("Simulated scientific failure")

    with pytest.raises(RuntimeError):
        execute_step(
            "qc",
            cfg,
            fail,
            sampledir=project,
        )

    with execution_lock(
        output,
        timeout=0,
    ):
        pass


def test_lock_timeout_preserves_existing_cache(project):
    cfg = Config()

    cfg.locking.timeout_seconds = 0

    output = project / "qc"

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=project,
    )

    before = cache_path(output).read_bytes()

    with execution_lock(output):

        with pytest.raises(LockTimeoutError):

            execute_step(
                "qc",
                cfg,
                lambda: pytest.fail(
                    "Blocked computation must not run"
                ),
                sampledir=project,
                force=True,
            )

    assert cache_path(output).read_bytes() == before
    assert done_path(output).exists()


def test_provenance_excludes_execution_lock(project):
    cfg = Config()

    @transactional("qc")
    def run_qc(cfg, sampledir):
        produce_qc(sampledir / "qc")

    run_qc(cfg, project)

    output = project / "qc"

    record = json.loads(
        (output / "provenance.json").read_text()
    )

    names = {
        Path(row["path"]).name
        for row in record["outputs"]
    }

    assert ".execution.lock" not in names

    assert (
        output / ".execution.lock"
    ).exists()
