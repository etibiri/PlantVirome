"""Management of previously produced scientific outputs.

Only explicitly registered pipeline-owned files may be quarantined.

Unknown files are never removed automatically.
"""

import tempfile

from dataclasses import dataclass
from pathlib import Path

from .dependencies import validate_step


class OutputManagementError(RuntimeError):
    """Unsafe or unsuccessful output management operation."""


# Files owned by QC, including temporary and conditional outputs.
#
# This registry is independent of the current configuration so that
# outputs produced under previous configurations are also handled.

OWNED_OUTPUTS: dict[str, tuple[str, ...]] = {
    "qc": (
        "reads.qc.fastq.gz",
        "stats.json",
        "raw.fastq.gz",
        "trimmed.fastq.gz",
        "reads.qc.fastq",
    ),
    "hostdeplete": (
        "reads.nonhost.fastq.gz",
        "reads.host.fastq.gz",
        "stats.json",
        "host_panel.fa",
        "host.paf",
    ),
    "rca": (
        "units.fasta",
        "units.flagged.fasta",
        "reads.tsv",
        "stats.json",
        "tidehunter.tsv",
    ),
}


@dataclass(frozen=True)
class QuarantinedFile:
    """A scientific output moved before recomputation."""

    original: Path
    archived: Path


@dataclass(frozen=True)
class OutputQuarantine:
    """Previously produced files isolated from a new execution."""

    directory: Path | None = None
    files: tuple[QuarantinedFile, ...] = ()


def owned_output_paths(
    step: str,
    outdir: Path,
) -> tuple[Path, ...]:
    """Return explicitly registered outputs for a step."""

    validate_step(step)

    root = Path(outdir)

    return tuple(
        root / name
        for name in OWNED_OUTPUTS.get(step, ())
    )


def validate_owned_path(
    path: Path,
    root: Path,
) -> None:
    """Reject unsafe output paths."""

    try:
        relative = path.relative_to(root)
    except ValueError as exc:
        raise OutputManagementError(
            f"Output is outside its step directory: {path}"
        ) from exc

    if ".." in relative.parts:
        raise OutputManagementError(
            f"Invalid output path: {path}"
        )

    current = root

    if current.is_symlink():
        raise OutputManagementError(
            f"Step directory is a symbolic link: {root}"
        )

    for component in relative.parts:
        current = current / component

        if current.is_symlink():
            raise OutputManagementError(
                f"Symbolic link is not an owned regular output: {current}"
            )

    if path.exists() and not path.is_file():
        raise OutputManagementError(
            f"Expected a regular output file: {path}"
        )


def quarantine_outputs(
    step: str,
    outdir: Path,
) -> OutputQuarantine:
    """Move previously produced outputs into an isolated directory.

    Unknown files are preserved.

    Files are moved on the same filesystem rather than copied.
    """

    root = Path(outdir)

    candidates = owned_output_paths(
        step,
        root,
    )

    if not candidates:
        return OutputQuarantine()

    # Validate all candidates before moving any file.
    for path in candidates:
        validate_owned_path(path, root)

    existing = tuple(
        path for path in candidates
        if path.is_file()
    )

    if not existing:
        return OutputQuarantine()

    quarantine_root = root / ".quarantine"

    if quarantine_root.is_symlink():
        raise OutputManagementError(
            f"Unsafe quarantine directory: {quarantine_root}"
        )

    quarantine_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    attempt_directory = Path(
        tempfile.mkdtemp(
            prefix="attempt-",
            dir=quarantine_root,
        )
    )

    moved = []

    try:

        for original in existing:

            relative = original.relative_to(root)

            archived = attempt_directory / relative

            archived.parent.mkdir(
                parents=True,
                exist_ok=True,
            )

            original.rename(archived)

            moved.append(
                QuarantinedFile(
                    original=original,
                    archived=archived,
                )
            )

    except BaseException as exc:

        if not isinstance(exc, Exception):
            raise

        raise OutputManagementError(
            "Cannot quarantine previous outputs. "
            f"Already moved files are retained in {attempt_directory}"
        ) from exc

    return OutputQuarantine(
        directory=attempt_directory,
        files=tuple(moved),
    )


def discard_quarantine(
    quarantine: OutputQuarantine,
) -> None:
    """Remove only files recorded in a successful transaction's quarantine.

    Unknown files are not removed recursively.
    """

    directory = quarantine.directory

    if directory is None:
        return

    for item in quarantine.files:

        validate_owned_path(
            item.archived,
            directory,
        )

        item.archived.unlink(
            missing_ok=True,
        )

    # Remove empty directories only.
    parents = sorted(
        {
            item.archived.parent
            for item in quarantine.files
        },
        key=lambda path: len(path.parts),
        reverse=True,
    )

    for parent in parents:

        if parent != directory:

            try:
                parent.rmdir()
            except OSError:
                pass

    try:
        directory.rmdir()
    except OSError:
        pass

    try:
        directory.parent.rmdir()
    except OSError:
        pass
