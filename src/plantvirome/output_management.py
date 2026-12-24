"""Management of previously produced scientific outputs.

Only explicitly registered pipeline-owned files and directories
may be quarantined.

Registered directories are exclusively owned by the pipeline.
Unknown entries outside those directories are preserved.
Archived directory inventories are checked before cleanup.
"""

import os
import stat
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
    "assemble": (
        "contigs.fasta",
        "contigs.tsv",
        "contigs.prepolish.fasta",
        "seed.fa",
        "units.fa",
        "seed.paf",
        "flye_contigs.fa",
        "flye_contigs.tsv",
        "viral_reads.tsv",
        "viral_reads.fastq.gz",
        "flye_input.fastq.gz",
        "polish.fa",
        "polish.out.fa",
        "polish.paf",
        "polish_input.fastq.gz",
    ),
    "species": (
        "species.tsv",
        "contigs_vs_refs.paf",
    ),
    "classify": (
        "taxonomy.tsv",
        "diamond.tsv",
    ),
    "abundance": (
        "abundance.tsv",
        "chimeras.tsv",
        "reads_vs_contigs.paf",
    ),
    "satellite": (
        "satellites.tsv",
    ),
    "variety": (
        "coverage.tsv",
        "variants.tsv",
        "consensus.fasta",
        "refs.fa",
        "reads_vs_refs.paf",
    ),
}


# Explicitly owned directory trees.
#
# Directory ownership includes their complete contents.
# Keep this registry independent of the active configuration.
OWNED_DIRECTORIES: dict[str, tuple[str, ...]] = {
    "assemble": (
        "flye",
        "medaka",
    ),
}


@dataclass(frozen=True)
class QuarantinedFile:
    """A scientific output moved before recomputation."""

    original: Path
    archived: Path


@dataclass(frozen=True)
class DirectoryEntry:
    """Identity of one entry in an owned directory tree."""

    relative_path: str
    kind: str
    device: int
    inode: int
    mode: int
    size: int
    mtime_ns: int


@dataclass(frozen=True)
class QuarantinedDirectory:
    """An owned directory isolated before recomputation."""

    original: Path
    archived: Path
    inventory: tuple[DirectoryEntry, ...]


@dataclass(frozen=True)
class OutputQuarantine:
    """Previously produced files isolated from a new execution."""

    directory: Path | None = None
    files: tuple[QuarantinedFile, ...] = ()
    directories: tuple[QuarantinedDirectory, ...] = ()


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


def owned_directory_paths(
    step: str,
    outdir: Path,
) -> tuple[Path, ...]:
    """Return explicitly registered directory trees."""

    validate_step(step)

    root = Path(outdir)

    return tuple(
        root / name
        for name in OWNED_DIRECTORIES.get(step, ())
    )


def validate_owned_path(
    path: Path,
    root: Path,
    *,
    directory: bool = False,
) -> None:
    """Reject unsafe output paths."""

    try:
        relative = path.relative_to(root)
    except ValueError as exc:
        raise OutputManagementError(
            f"Output is outside its step directory: {path}"
        ) from exc

    if not relative.parts or ".." in relative.parts:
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

    if path.exists():

        valid_type = (
            path.is_dir()
            if directory
            else path.is_file()
        )

        if not valid_type:

            expected = (
                "directory"
                if directory
                else "regular output file"
            )

            raise OutputManagementError(
                f"Expected a {expected}: {path}"
            )


def directory_inventory(
    root: Path,
) -> tuple[DirectoryEntry, ...]:
    """Inventory a directory without following symbolic links.

    Symbolic links, special files and nested mount points
    are rejected under the initial strict ownership policy.
    """

    root = Path(root)
    entries = []

    try:
        root_stat = root.lstat()

        if not stat.S_ISDIR(root_stat.st_mode):
            raise OutputManagementError(
                f"Expected an owned directory: {root}"
            )

        device = root_stat.st_dev

        if os.path.ismount(root):
            raise OutputManagementError(
                f"Owned directory is a mount point: {root}"
            )

        def visit(path: Path) -> None:

            info = path.lstat()

            if stat.S_ISLNK(info.st_mode):
                raise OutputManagementError(
                    f"Symbolic link inside owned directory: {path}"
                )

            if info.st_dev != device:
                raise OutputManagementError(
                    f"Filesystem boundary inside owned directory: {path}"
                )

            if stat.S_ISDIR(info.st_mode):

                if path != root and os.path.ismount(path):
                    raise OutputManagementError(
                        f"Mount point inside owned directory: {path}"
                    )

                kind = "directory"

            elif stat.S_ISREG(info.st_mode):
                kind = "file"

            else:
                raise OutputManagementError(
                    f"Unsupported entry inside owned directory: {path}"
                )

            entries.append(
                DirectoryEntry(
                    relative_path=path.relative_to(root).as_posix(),
                    kind=kind,
                    device=info.st_dev,
                    inode=info.st_ino,
                    mode=info.st_mode,
                    size=info.st_size,
                    mtime_ns=info.st_mtime_ns,
                )
            )

            if kind == "directory":

                for child in sorted(path.iterdir()):
                    visit(child)

        visit(root)

    except OSError as exc:

        raise OutputManagementError(
            f"Cannot inventory owned directory: {root}"
        ) from exc

    return tuple(entries)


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

    directory_candidates = owned_directory_paths(
        step,
        root,
    )

    all_candidates = candidates + directory_candidates

    if not all_candidates:
        return OutputQuarantine()

    # Reject duplicate and overlapping ownership declarations.
    for index, path in enumerate(all_candidates):

        for other in all_candidates[index + 1:]:

            if (
                path == other
                or path in other.parents
                or other in path.parents
            ):
                raise OutputManagementError(
                    f"Overlapping owned outputs: {path}, {other}"
                )

    # Validate every candidate before moving anything.
    for path in candidates:
        validate_owned_path(path, root)

    inventories = {}

    for path in directory_candidates:

        validate_owned_path(
            path,
            root,
            directory=True,
        )

        if path.exists():

            inventories[path] = directory_inventory(path)

            if path.lstat().st_dev != root.stat().st_dev:
                raise OutputManagementError(
                    f"Owned directory is on another filesystem: {path}"
                )

    existing = tuple(
        path for path in candidates
        if path.is_file()
    )

    existing_directories = tuple(inventories)

    if not existing and not existing_directories:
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

    if (
        not quarantine_root.is_dir()
        or quarantine_root.stat().st_dev != root.stat().st_dev
        or os.path.ismount(quarantine_root)
    ):
        raise OutputManagementError(
            f"Unsafe quarantine directory: {quarantine_root}"
        )

    attempt_directory = Path(
        tempfile.mkdtemp(
            prefix="attempt-",
            dir=quarantine_root,
        )
    )

    moved = []
    moved_directories = []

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

        for original in existing_directories:

            validate_owned_path(
                original,
                root,
                directory=True,
            )

            if directory_inventory(original) != inventories[original]:
                raise OutputManagementError(
                    f"Owned directory changed before quarantine: {original}"
                )

            relative = original.relative_to(root)
            archived = attempt_directory / relative

            archived.parent.mkdir(
                parents=True,
                exist_ok=True,
            )

            original.rename(archived)

            observed = directory_inventory(archived)

            if observed != inventories[original]:
                raise OutputManagementError(
                    f"Owned directory changed during quarantine: {archived}"
                )

            moved_directories.append(
                QuarantinedDirectory(
                    original=original,
                    archived=archived,
                    inventory=observed,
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
        directories=tuple(moved_directories),
    )


def safe_directory_cleanup_supported() -> bool:
    """Return whether inventory-bound directory cleanup is supported."""

    return (
        hasattr(os, "O_DIRECTORY")
        and hasattr(os, "O_NOFOLLOW")
        and os.open in os.supports_dir_fd
        and os.stat in os.supports_dir_fd
        and os.unlink in os.supports_dir_fd
        and os.rmdir in os.supports_dir_fd
        and os.stat in os.supports_follow_symlinks
        and os.listdir in os.supports_fd
    )


def verify_inventory_entry(
    info,
    expected: DirectoryEntry,
    *,
    check_metadata: bool = True,
) -> None:
    """Validate the identity of an explicitly inventoried entry."""

    expected_type = (
        stat.S_ISDIR(info.st_mode)
        if expected.kind == "directory"
        else stat.S_ISREG(info.st_mode)
    )

    if (
        not expected_type
        or info.st_dev != expected.device
        or info.st_ino != expected.inode
        or info.st_mode != expected.mode
    ):
        raise OutputManagementError(
            "Inventoried entry identity changed: "
            f"{expected.relative_path}"
        )

    if check_metadata and (
        info.st_size != expected.size
        or info.st_mtime_ns != expected.mtime_ns
    ):
        raise OutputManagementError(
            "Inventoried entry metadata changed: "
            f"{expected.relative_path}"
        )


def discard_owned_directory(
    item: QuarantinedDirectory,
) -> None:
    """Delete only explicitly inventoried entries.

    Directory traversal and deletion use relative POSIX operations.
    Unknown entries are never selected for deletion.

    A concurrent modification can leave a partially cleaned directory.
    Such residual directories are retained for manual inspection.
    """

    if not safe_directory_cleanup_supported():
        raise OutputManagementError(
            "Inventory-bound directory cleanup is unavailable"
        )

    if directory_inventory(item.archived) != item.inventory:
        raise OutputManagementError(
            "Quarantined directory inventory changed: "
            f"{item.archived}"
        )

    entries = {
        entry.relative_path: entry
        for entry in item.inventory
    }

    if "." not in entries:
        raise OutputManagementError(
            "Missing root directory inventory entry"
        )

    if len(entries) != len(item.inventory):
        raise OutputManagementError(
            "Duplicate directory inventory entries"
        )

    children = {}

    for name, entry in entries.items():

        if name == ".":
            continue

        relative = Path(name)

        if (
            relative.is_absolute()
            or ".." in relative.parts
            or not relative.parts
        ):
            raise OutputManagementError(
                f"Invalid inventory path: {name}"
            )

        parent = relative.parent.as_posix()

        if (
            parent not in entries
            or entries[parent].kind != "directory"
        ):
            raise OutputManagementError(
                f"Missing inventoried parent: {name}"
            )

        children.setdefault(parent, []).append(
            (relative.name, entry)
        )

    flags = (
        os.O_RDONLY
        | os.O_DIRECTORY
        | os.O_NOFOLLOW
        | getattr(os, "O_CLOEXEC", 0)
    )

    def clean_directory(fd, relative_name):

        expected = entries[relative_name]

        verify_inventory_entry(
            os.fstat(fd),
            expected,
        )

        expected_children = children.get(
            relative_name,
            [],
        )

        expected_names = {
            name for name, _ in expected_children
        }

        observed_names = set(os.listdir(fd))

        if observed_names != expected_names:
            raise OutputManagementError(
                "Unexpected directory entries: "
                f"{relative_name}"
            )

        for name, child in sorted(
            expected_children,
            key=lambda row: row[0],
        ):

            info = os.stat(
                name,
                dir_fd=fd,
                follow_symlinks=False,
            )

            verify_inventory_entry(info, child)

            if child.kind == "file":

                os.unlink(name, dir_fd=fd)

            elif child.kind == "directory":

                child_fd = os.open(
                    name,
                    flags,
                    dir_fd=fd,
                )

                try:
                    clean_directory(
                        child_fd,
                        child.relative_path,
                    )

                    # Directory metadata changes legitimately
                    # when its recorded children are removed.
                    verify_inventory_entry(
                        os.fstat(child_fd),
                        child,
                        check_metadata=False,
                    )

                    verify_inventory_entry(
                        os.stat(
                            name,
                            dir_fd=fd,
                            follow_symlinks=False,
                        ),
                        child,
                        check_metadata=False,
                    )

                    # Fails without deleting unexpected contents.
                    os.rmdir(name, dir_fd=fd)

                finally:
                    os.close(child_fd)

            else:

                raise OutputManagementError(
                    f"Unsupported inventory type: {child.kind}"
                )

        if os.listdir(fd):
            raise OutputManagementError(
                "Unexpected residual entries in "
                f"{relative_name}"
            )

    parent_fd = None
    root_fd = None

    try:

        parent_fd = os.open(
            item.archived.parent,
            flags,
        )

        root_fd = os.open(
            item.archived.name,
            flags,
            dir_fd=parent_fd,
        )

        clean_directory(root_fd, ".")

        verify_inventory_entry(
            os.fstat(root_fd),
            entries["."],
            check_metadata=False,
        )

        verify_inventory_entry(
            os.stat(
                item.archived.name,
                dir_fd=parent_fd,
                follow_symlinks=False,
            ),
            entries["."],
            check_metadata=False,
        )

        os.rmdir(
            item.archived.name,
            dir_fd=parent_fd,
        )

    except OSError as exc:

        raise OutputManagementError(
            "Cannot completely clean inventoried directory; "
            f"residual entries retained in {item.archived}"
        ) from exc

    finally:

        if root_fd is not None:
            os.close(root_fd)

        if parent_fd is not None:
            os.close(parent_fd)


def discard_quarantine(
    quarantine: OutputQuarantine,
) -> None:
    """Remove recorded outputs from a successful transaction.

    Directory trees are removed only when their recorded
    inventories remain unchanged.

    Unknown entries outside recorded directory trees are preserved.
    """

    directory = quarantine.directory

    if directory is None:
        return

    if directory.is_symlink() or directory.parent.is_symlink():
        raise OutputManagementError(
            f"Unsafe quarantine path: {directory}"
        )

    # Preflight all recorded entries before deleting any of them.
    for item in quarantine.files:

        validate_owned_path(
            item.archived,
            directory,
        )

    if quarantine.directories:

        if not safe_directory_cleanup_supported():
            raise OutputManagementError(
                "Inventory-bound directory cleanup is unavailable"
            )

        for item in quarantine.directories:

            validate_owned_path(
                item.archived,
                directory,
                directory=True,
            )

            if directory_inventory(item.archived) != item.inventory:
                raise OutputManagementError(
                    "Quarantined directory inventory changed: "
                    f"{item.archived}"
                )

    for item in quarantine.files:

        item.archived.unlink(
            missing_ok=True,
        )

    for item in quarantine.directories:

        if directory_inventory(item.archived) != item.inventory:
            raise OutputManagementError(
                "Quarantined directory changed before cleanup: "
                f"{item.archived}"
            )

        discard_owned_directory(item)

    # Remove empty directories only.
    parents = sorted(
        {
            item.archived.parent
            for item in (
                *quarantine.files,
                *quarantine.directories,
            )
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
