"""Computational software identity for PlantVirome.

Software identity is independent of installation paths,
timestamps, hostnames and Slurm job identifiers.

Source files and executable contents are fingerprinted with
SHA-256 independently of the scientific input fingerprint mode.
"""

import hashlib
import importlib.metadata as metadata
import platform
import shutil
import sys

from pathlib import Path
from typing import Any

from . import __version__

from .config import Config

from .dependencies import validate_step

from .doctor import (
    required_tools,
    probe,
)

from .fingerprint import canonical_digest

from .provenance import source_revision


SOFTWARE_IDENTITY_SCHEMA_VERSION = 1

HASH_BLOCK_SIZE = 1024 * 1024

PYTHON_DISTRIBUTIONS = (
    "typer",
    "pydantic",
    "pyyaml",
    "numpy",
    "scipy",
    "pyrodigal-gv",
)


class SoftwareIdentityError(RuntimeError):
    """Software identity cannot be established reliably."""


# ============================================================
# FILE HASHING
# ============================================================

def file_sha256(path: Path) -> str:
    """Hash a regular file and detect changes during hashing."""

    path = Path(path)

    try:

        before = path.stat()

        if not path.is_file():

            raise SoftwareIdentityError(
                f"Not a regular software file: {path}"
            )

        digest = hashlib.sha256()

        with path.open("rb") as handle:

            for block in iter(
                lambda: handle.read(HASH_BLOCK_SIZE),
                b"",
            ):

                digest.update(block)

        after = path.stat()

    except OSError as exc:

        raise SoftwareIdentityError(
            f"Cannot fingerprint software file: {path}"
        ) from exc

    def signature(stat):

        return (
            stat.st_dev,
            stat.st_ino,
            stat.st_size,
            stat.st_mtime_ns,
            stat.st_ctime_ns,
        )

    if signature(before) != signature(after):

        raise SoftwareIdentityError(
            f"Software file changed during hashing: {path}"
        )

    return digest.hexdigest()


# ============================================================
# PLANTVIROME SOURCE IDENTITY
# ============================================================

def package_root() -> Path:
    """Return the directory containing PlantVirome Python code."""

    return Path(__file__).resolve().parent


def source_manifest(
    root: Path | None = None,
) -> list[dict[str, str]]:
    """Build a path-independent manifest of package source files."""

    root = (
        package_root()
        if root is None
        else Path(root)
    )

    if not root.is_dir():

        raise SoftwareIdentityError(
            f"Invalid PlantVirome package directory: {root}"
        )

    rows = []

    for path in sorted(root.rglob("*.py")):

        relative = path.relative_to(root)

        if "__pycache__" in relative.parts:

            continue

        if path.is_symlink():

            raise SoftwareIdentityError(
                f"Unexpected source symbolic link: {path}"
            )

        if not path.is_file():

            continue

        rows.append({
            "relative_path": relative.as_posix(),

            "sha256": file_sha256(path),
        })

    if not rows:

        raise SoftwareIdentityError(
            "No PlantVirome Python source files discovered"
        )

    return rows


def source_digest(
    root: Path | None = None,
) -> str:
    """Calculate a deterministic package source digest."""

    return canonical_digest(
        source_manifest(root)
    )


# ============================================================
# PYTHON ENVIRONMENT
# ============================================================

def python_dependency_versions() -> dict[str, str | None]:
    """Return installed versions of relevant Python distributions."""

    versions = {}

    for name in PYTHON_DISTRIBUTIONS:

        try:

            versions[name] = metadata.version(name)

        except metadata.PackageNotFoundError:

            versions[name] = None

    return versions


def python_identity() -> dict[str, Any]:
    """Return computationally relevant Python metadata."""

    return {
        "implementation": (
            platform.python_implementation()
        ),

        "version": platform.python_version(),

        "cache_tag": (
            sys.implementation.cache_tag
        ),

        "machine": platform.machine(),

        "byteorder": sys.byteorder,

        "dependencies": (
            python_dependency_versions()
        ),
    }


# ============================================================
# EXTERNAL EXECUTABLES
# ============================================================

def executable_identity(
    name: str,
) -> dict[str, Any]:
    """Identify an external executable without embedding its path."""

    executable = shutil.which(name)

    if executable is None:

        raise SoftwareIdentityError(
            f"Required executable not found: {name}"
        )

    path = Path(executable).resolve(strict=True)

    before = file_sha256(path)

    report = probe(
        name,
        True,
    )

    # The executable must remain the same throughout probing.
    current = shutil.which(name)

    if (
        current is None
        or Path(current).resolve(strict=True) != path
    ):

        raise SoftwareIdentityError(
            f"Executable changed during probing: {name}"
        )

    after = file_sha256(path)

    if before != after:

        raise SoftwareIdentityError(
            f"Executable content changed during probing: {name}"
        )

    if report.get("status") == "FAIL":

        raise SoftwareIdentityError(
            f"Executable probe failed: {name}"
        )

    return {
        "name": name,

        "version": report.get("version"),

        "sha256": before,
    }


def external_tool_identity(
    step: str,
    cfg: Config,
) -> dict[str, dict[str, Any]]:
    """Identify only tools potentially required by the selected step."""

    validate_step(step)

    names = sorted(
        required_tools(
            cfg,
            [step],
        )
    )

    return {
        name: executable_identity(name)

        for name in names
    }


# ============================================================
# COMPUTATIONAL SOFTWARE IDENTITY
# ============================================================

def build_software_identity(
    step: str,
    cfg: Config,
    *,
    root: Path | None = None,
    include_tools: bool = True,
) -> dict[str, Any]:
    """Build the computational software identity for one step."""

    validate_step(step)

    manifest = source_manifest(root)

    return {
        "schema_version": (
            SOFTWARE_IDENTITY_SCHEMA_VERSION
        ),

        "plantvirome": {
            "version": __version__,

            "source_sha256": (
                canonical_digest(manifest)
            ),

            "source_file_count": len(manifest),
        },

        "python": python_identity(),

        "external_tools_included": include_tools,

        "external_tools": (
            external_tool_identity(
                step,
                cfg,
            )
            if include_tools
            else {}
        ),
    }


def software_digest(
    step: str,
    cfg: Config,
    *,
    root: Path | None = None,
    include_tools: bool = True,
) -> str:
    """Calculate the software identity digest."""

    identity = build_software_identity(
        step,
        cfg,
        root=root,
        include_tools=include_tools,
    )

    return canonical_digest(identity)


# ============================================================
# DESCRIPTIVE SOFTWARE METADATA
# ============================================================

def software_metadata(
    step: str,
    cfg: Config,
) -> dict[str, Any]:
    """Return descriptive installation metadata for provenance.

    These fields must not be included directly in cache keys.
    """

    validate_step(step)

    names = sorted(
        required_tools(
            cfg,
            [step],
        )
    )

    return {
        "package_root": str(package_root()),

        "source_revision": source_revision(),

        "python_executable": sys.executable,

        "platform": platform.platform(),

        "executables": {
            name: shutil.which(name)

            for name in names
        },
    }
