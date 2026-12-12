"""Best-effort directory visibility refresh.

Directory enumeration may improve the visibility of remotely
published metadata on network filesystems such as NFS.

This module does not provide a distributed consistency guarantee
and must not be used as a replacement for execution locking or
transaction reconciliation.
"""

from __future__ import annotations

import os
import stat

from dataclasses import dataclass
from pathlib import Path


class FilesystemVisibilityError(RuntimeError):
    """Raised when a transaction directory cannot be inspected."""


@dataclass(frozen=True)
class VisibilityResult:
    """Result of a directory visibility refresh."""

    directory: Path
    exists: bool
    entries: tuple[str, ...]


def refresh_directory(
    directory: Path,
    *,
    missing_ok: bool = True,
) -> VisibilityResult:
    """Enumerate a directory without modifying its contents.

    This operation is intended to mitigate stale directory lookup
    information on network filesystems.

    Missing directories may be accepted for cache validation
    before the first execution. Other filesystem errors are
    propagated explicitly.
    """

    directory = Path(directory)

    try:
        metadata = directory.lstat()

    except FileNotFoundError as exc:

        if missing_ok:
            return VisibilityResult(
                directory=directory,
                exists=False,
                entries=(),
            )

        raise FilesystemVisibilityError(
            f"Directory does not exist: {directory}"
        ) from exc

    except OSError as exc:
        raise FilesystemVisibilityError(
            f"Cannot inspect directory {directory}: {exc}"
        ) from exc

    if stat.S_ISLNK(metadata.st_mode):
        raise FilesystemVisibilityError(
            f"Symbolic link directory rejected: {directory}"
        )

    if not stat.S_ISDIR(metadata.st_mode):
        raise FilesystemVisibilityError(
            f"Expected a directory: {directory}"
        )

    try:

        with os.scandir(directory) as iterator:

            entries = tuple(
                sorted(entry.name for entry in iterator)
            )

    except OSError as exc:
        raise FilesystemVisibilityError(
            f"Cannot enumerate directory {directory}: {exc}"
        ) from exc

    return VisibilityResult(
        directory=directory,
        exists=True,
        entries=entries,
    )


def refresh_transaction_visibility(
    outdir: Path,
    *,
    missing_ok: bool = True,
) -> tuple[VisibilityResult, ...]:
    """Refresh transaction and provenance directory visibility.

    The main transaction directory is enumerated first so that
    recently published entries can become visible before checking
    the provenance directory.

    No recursive traversal of scientific outputs is performed.
    """

    output = Path(outdir)

    main = refresh_directory(
        output,
        missing_ok=missing_ok,
    )

    results = [main]

    if not main.exists:
        return tuple(results)

    if ".provenance" in main.entries:

        provenance = refresh_directory(
            output / ".provenance",
            missing_ok=False,
        )

        results.append(provenance)

    return tuple(results)
