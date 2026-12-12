"""Inter-process execution locks for PlantVirome.

Locks are associated with persistent lock files and are held
throughout the complete scientific execution transaction.

The lock file must never be removed while PlantVirome may be
using its associated inode.
"""

import errno
import fcntl
import math
import os
import stat
import time

from contextlib import contextmanager
from pathlib import Path
from typing import Iterator


LOCK_FILENAME = ".execution.lock"

DEFAULT_LOCK_TIMEOUT = 3600.0
DEFAULT_POLL_INTERVAL = 0.2


class LockError(RuntimeError):
    """Base exception for execution locking."""


class LockTimeoutError(LockError):
    """The execution lock could not be acquired within the timeout."""


class LockFilesystemError(LockError):
    """The lock file or filesystem cannot support safe locking."""


def lock_path(outdir: Path) -> Path:
    """Return the persistent lock file for a step."""
    return Path(outdir) / LOCK_FILENAME


def validate_lock_options(
    timeout: float | None,
    poll_interval: float,
) -> None:
    """Validate lock timing parameters."""

    if timeout is not None:
        if (
            not math.isfinite(timeout)
            or timeout < 0
        ):
            raise ValueError(
                "Lock timeout must be finite and non-negative"
            )

    if (
        not math.isfinite(poll_interval)
        or poll_interval <= 0
    ):
        raise ValueError(
            "Lock polling interval must be finite and positive"
        )


def open_lock_file(path: Path) -> int:
    """Open a persistent regular lock file without truncating it."""

    flags = (
        os.O_CREAT
        | os.O_RDWR
        | os.O_CLOEXEC
        | os.O_NOFOLLOW
        | os.O_NONBLOCK
    )

    try:
        descriptor = os.open(
            path,
            flags,
            0o660,
        )
    except OSError as exc:
        raise LockFilesystemError(
            f"Cannot open execution lock: {path}: {exc}"
        ) from exc

    try:
        metadata = os.fstat(descriptor)

        if not stat.S_ISREG(metadata.st_mode):
            raise LockFilesystemError(
                f"Execution lock is not a regular file: {path}"
            )

        return descriptor

    except BaseException:
        os.close(descriptor)
        raise


@contextmanager
def execution_lock(
    outdir: Path,
    *,
    timeout: float | None = DEFAULT_LOCK_TIMEOUT,
    poll_interval: float = DEFAULT_POLL_INTERVAL,
) -> Iterator[Path]:
    """Acquire and release an exclusive inter-process execution lock.

    A timeout of zero requests immediate acquisition.
    A timeout of None permits indefinite waiting.

    The lock file remains on disk after release.
    """

    validate_lock_options(
        timeout,
        poll_interval,
    )

    output = Path(outdir)

    if output.is_symlink():
        raise LockFilesystemError(
            f"Step output directory is a symbolic link: {output}"
        )

    try:
        output.mkdir(
            parents=True,
            exist_ok=True,
        )
    except OSError as exc:
        raise LockFilesystemError(
            f"Cannot prepare execution directory: {output}: {exc}"
        ) from exc

    path = lock_path(output)

    descriptor = open_lock_file(path)

    acquired = False
    started = time.monotonic()

    try:
        while True:

            try:
                fcntl.flock(
                    descriptor,
                    fcntl.LOCK_EX | fcntl.LOCK_NB,
                )

                acquired = True
                break

            except InterruptedError:
                continue

            except OSError as exc:

                if exc.errno not in {
                    errno.EACCES,
                    errno.EAGAIN,
                }:
                    raise LockFilesystemError(
                        f"Cannot acquire execution lock: {path}: {exc}"
                    ) from exc

            elapsed = time.monotonic() - started

            if timeout is not None:

                remaining = timeout - elapsed

                if remaining <= 0:
                    raise LockTimeoutError(
                        "Execution lock acquisition timed out "
                        f"after {elapsed:.3f}s: {path}"
                    )

                time.sleep(
                    min(
                        poll_interval,
                        remaining,
                    )
                )

            else:
                time.sleep(poll_interval)

        # Verify that the path still references the inode
        # associated with the acquired lock.
        try:
            opened = os.fstat(descriptor)
            current = path.stat(follow_symlinks=False)

        except OSError as exc:
            raise LockFilesystemError(
                f"Execution lock path disappeared: {path}"
            ) from exc

        if (
            not stat.S_ISREG(current.st_mode)
            or opened.st_dev != current.st_dev
            or opened.st_ino != current.st_ino
        ):
            raise LockFilesystemError(
                f"Execution lock inode changed: {path}"
            )

        yield path

    finally:
        try:
            if acquired:
                fcntl.flock(
                    descriptor,
                    fcntl.LOCK_UN,
                )
        finally:
            os.close(descriptor)
