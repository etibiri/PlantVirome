"""Publish completed attempts without reusing another attempt's scratch data."""

import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Iterator

from .locking import execution_lock
from .runner import run


def _require_absent(path: Path) -> None:
    try:
        path.lstat()
    except FileNotFoundError:
        return
    raise FileExistsError(f"Output already exists: {path}")


@contextmanager
def staged_directory(destination: Path) -> Iterator[Path]:
    """Commit on normal exit only. Writers must share this publication lock.

    The lock is distinct from the outer step lock. A hard kill may leave
    private scratch data. Never delete another attempt on a retry.
    """
    destination = Path(destination).absolute()
    _require_absent(destination)
    locks = destination.parent / ".publication"
    if destination == locks:
        raise ValueError("Reserved publication directory")
    with TemporaryDirectory(dir=destination.parent, prefix=".attempt-") as tmp:
        payload = Path(tmp) / "payload"
        payload.mkdir()
        yield payload
        with execution_lock(locks):
            _require_absent(destination)
            payload.rename(destination)


def run_atomic(cmd: list[str], *, stdout: Path, cwd: Path | None = None) -> None:
    """Publish a new regular file only after successful command completion.

    A same-filesystem hard link prevents replacement even on a racing create.
    Unsupported hard links fail closed. This does not validate file contents.
    """
    stdout = Path(stdout).absolute()
    _require_absent(stdout)
    with TemporaryDirectory(dir=stdout.parent, prefix=".stdout-") as tmp:
        partial = Path(tmp) / "output"
        run(cmd, stdout=partial, cwd=cwd)
        os.link(partial, stdout)
