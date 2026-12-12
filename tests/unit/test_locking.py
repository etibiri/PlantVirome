"""Tests for inter-process execution locking."""

import multiprocessing as mp
import os
import signal
import time

from pathlib import Path

import pytest

from plantvirome.config import Config

from plantvirome.locking import (
    LockFilesystemError,
    LockTimeoutError,
    execution_lock,
    lock_path,
)


def hold_lock(directory, ready, release):
    with execution_lock(
        Path(directory),
        timeout=10,
        poll_interval=0.02,
    ):
        ready.set()

        if not release.wait(20):
            raise RuntimeError("Test release signal missing")


def acquire_lock(directory, ready, acquired):
    ready.set()

    with execution_lock(
        Path(directory),
        timeout=10,
        poll_interval=0.02,
    ):
        acquired.set()


def cleanup_process(process):
    process.join(timeout=3)

    if process.is_alive():
        process.kill()
        process.join(timeout=5)

    process.close()


# ============================================================
# BASIC LOCK OPERATIONS
# ============================================================

def test_lock_path(tmp_path):
    assert lock_path(tmp_path) == (
        tmp_path / ".execution.lock"
    )


def test_lock_acquisition(tmp_path):
    with execution_lock(tmp_path) as path:
        assert path.is_file()

    assert path.is_file()


def test_lock_creates_output_directory(tmp_path):
    output = tmp_path / "sample01" / "qc"

    with execution_lock(output):
        assert output.is_dir()

    assert lock_path(output).is_file()


def test_lock_reacquisition(tmp_path):
    with execution_lock(tmp_path):
        pass

    with execution_lock(tmp_path, timeout=0):
        pass


def test_lock_inode_preserved(tmp_path):
    with execution_lock(tmp_path):
        first = lock_path(tmp_path).stat().st_ino

    with execution_lock(tmp_path):
        second = lock_path(tmp_path).stat().st_ino

    assert first == second


def test_lock_released_after_exception(tmp_path):
    with pytest.raises(RuntimeError):
        with execution_lock(tmp_path):
            raise RuntimeError("Scientific failure")

    with execution_lock(tmp_path, timeout=0):
        pass


@pytest.mark.parametrize(
    "exception",
    [KeyboardInterrupt, SystemExit],
)
def test_lock_released_after_interruption(
    tmp_path,
    exception,
):
    with pytest.raises(exception):
        with execution_lock(tmp_path):
            raise exception()

    with execution_lock(tmp_path, timeout=0):
        pass


# ============================================================
# LOCK OPTION VALIDATION
# ============================================================

@pytest.mark.parametrize(
    "timeout",
    [-1, float("inf"), float("nan")],
)
def test_invalid_timeout(tmp_path, timeout):
    with pytest.raises(ValueError):
        with execution_lock(
            tmp_path,
            timeout=timeout,
        ):
            pass


@pytest.mark.parametrize(
    "interval",
    [0, -1, float("inf"), float("nan")],
)
def test_invalid_poll_interval(tmp_path, interval):
    with pytest.raises(ValueError):
        with execution_lock(
            tmp_path,
            poll_interval=interval,
        ):
            pass


def test_configuration_defaults():
    cfg = Config()

    assert cfg.locking.timeout_seconds == 3600.0
    assert cfg.locking.poll_interval_seconds == 0.2


# ============================================================
# FILESYSTEM SAFETY
# ============================================================

def test_lock_symbolic_link_rejected(tmp_path):
    target = tmp_path / "important.txt"
    target.write_text("preserve")

    lock_path(tmp_path).symlink_to(target)

    with pytest.raises(LockFilesystemError):
        with execution_lock(tmp_path):
            pass

    assert target.read_text() == "preserve"


def test_lock_directory_rejected(tmp_path):
    lock_path(tmp_path).mkdir()

    with pytest.raises(LockFilesystemError):
        with execution_lock(tmp_path):
            pass


def test_output_directory_symlink_rejected(tmp_path):
    target = tmp_path / "target"
    target.mkdir()

    output = tmp_path / "output"
    output.symlink_to(
        target,
        target_is_directory=True,
    )

    with pytest.raises(LockFilesystemError):
        with execution_lock(output):
            pass


def test_lock_fifo_rejected(tmp_path):
    os.mkfifo(lock_path(tmp_path))

    with pytest.raises(LockFilesystemError):
        with execution_lock(tmp_path):
            pass


# ============================================================
# INTER-PROCESS EXCLUSION
# ============================================================

def test_lock_timeout_between_processes(tmp_path):
    context = mp.get_context("spawn")

    ready = context.Event()
    release = context.Event()

    process = context.Process(
        target=hold_lock,
        args=(str(tmp_path), ready, release),
    )

    process.start()

    try:
        assert ready.wait(10)

        with pytest.raises(LockTimeoutError):
            with execution_lock(
                tmp_path,
                timeout=0.15,
                poll_interval=0.02,
            ):
                pass

    finally:
        release.set()
        cleanup_process(process)


def test_immediate_timeout(tmp_path):
    context = mp.get_context("spawn")

    ready = context.Event()
    release = context.Event()

    process = context.Process(
        target=hold_lock,
        args=(str(tmp_path), ready, release),
    )

    process.start()

    try:
        assert ready.wait(10)

        with pytest.raises(LockTimeoutError):
            with execution_lock(
                tmp_path,
                timeout=0,
            ):
                pass

    finally:
        release.set()
        cleanup_process(process)


def test_two_processes_are_serialized(tmp_path):
    context = mp.get_context("spawn")

    first_ready = context.Event()
    release = context.Event()

    second_ready = context.Event()
    acquired = context.Event()

    first = context.Process(
        target=hold_lock,
        args=(
            str(tmp_path),
            first_ready,
            release,
        ),
    )

    second = context.Process(
        target=acquire_lock,
        args=(
            str(tmp_path),
            second_ready,
            acquired,
        ),
    )

    first.start()

    try:
        assert first_ready.wait(10)

        second.start()

        try:
            assert second_ready.wait(10)
            assert not acquired.wait(0.2)

            release.set()

            assert acquired.wait(10)

        finally:
            release.set()
            cleanup_process(second)

    finally:
        release.set()
        cleanup_process(first)


def test_different_directories_are_independent(tmp_path):
    context = mp.get_context("spawn")

    first = tmp_path / "sample01" / "qc"
    second = tmp_path / "sample02" / "qc"

    ready = context.Event()
    release = context.Event()

    process = context.Process(
        target=hold_lock,
        args=(str(first), ready, release),
    )

    process.start()

    try:
        assert ready.wait(10)

        with execution_lock(
            second,
            timeout=0,
        ):
            assert lock_path(second).exists()

    finally:
        release.set()
        cleanup_process(process)


def test_lock_released_after_sigkill(tmp_path):
    """A killed lock owner must not prevent future acquisition."""

    import subprocess
    import sys

    output = tmp_path / "qc"
    output.mkdir()

    ready = tmp_path / "lock-acquired.ready"

    child_code = """
import sys
import time
from pathlib import Path
from plantvirome.locking import execution_lock

output = Path(sys.argv[1])
ready = Path(sys.argv[2])

with execution_lock(
    output,
    timeout=5,
    poll_interval=0.02,
):
    ready.touch()

    while True:
        time.sleep(0.1)
"""

    process = subprocess.Popen(
        [
            sys.executable,
            "-c",
            child_code,
            str(output),
            str(ready),
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )

    try:
        deadline = time.monotonic() + 10

        while not ready.is_file():
            if process.poll() is not None:
                pytest.fail(
                    f"Child exited prematurely: {process.returncode}"
                )

            if time.monotonic() >= deadline:
                pytest.fail(
                    "Child did not acquire the execution lock"
                )

            time.sleep(0.02)

        path = lock_path(output)
        inode_before = path.stat().st_ino

        # Confirm that the child really holds the lock.
        with pytest.raises(LockTimeoutError):
            with execution_lock(
                output,
                timeout=0,
            ):
                pytest.fail(
                    "Child process does not hold the lock"
                )

        # Terminate the actual lock owner abruptly.
        process.kill()
        process.wait(timeout=5)

        assert process.returncode == -signal.SIGKILL

        # The operating system must release the lock.
        with execution_lock(
            output,
            timeout=5,
            poll_interval=0.02,
        ):
            assert path.is_file()
            assert path.stat().st_ino == inode_before

    finally:
        if process.poll() is None:
            process.kill()

        process.wait(timeout=5)
