"""Minimal structural validation of scientific reference resources.

These checks establish basic resource accessibility and fundamental
taxonomy invariants. They do not certify complete database integrity.
"""

import stat

from pathlib import Path


class ResourceValidationError(RuntimeError):
    """A scientific reference resource is structurally invalid."""


def validate_reference_file(
    path: Path,
    *,
    allow_empty: bool = False,
) -> None:
    """Require an accessible regular file."""

    path = Path(path)

    try:
        metadata = path.stat()

        if not stat.S_ISREG(metadata.st_mode):
            raise ResourceValidationError(
                f"Not a regular file: {path}"
            )

        if not allow_empty and metadata.st_size == 0:
            raise ResourceValidationError(
                f"Empty required file: {path}"
            )

        with path.open("rb") as handle:
            handle.read(1)

    except OSError as exc:
        raise ResourceValidationError(
            f"Cannot access resource: {path}: {exc}"
        ) from exc


def _split_taxdump_record(line: str) -> list[str]:
    """Split a pipe-delimited NCBI taxonomy record."""

    return [
        field.strip()
        for field in line.rstrip("\r\n").split("|")
    ]


def _validate_root_node(path: Path) -> None:
    """Require a self-parented root taxid with a nonempty rank."""

    try:
        with path.open("rt", encoding="utf-8") as handle:
            for line in handle:
                fields = _split_taxdump_record(line)

                if len(fields) < 4 or fields[0] != "1":
                    continue

                if fields[1] != "1":
                    raise ResourceValidationError(
                        f"Invalid parent of root taxid 1: {path}"
                    )

                if not fields[2]:
                    raise ResourceValidationError(
                        f"Missing root rank: {path}"
                    )

                return

    except (OSError, UnicodeError) as exc:
        raise ResourceValidationError(
            f"Cannot read taxonomy nodes: {path}: {exc}"
        ) from exc

    raise ResourceValidationError(
        f"Root taxid 1 not found in {path}"
    )


def _validate_root_name(path: Path) -> None:
    """Require a scientific name for root taxid 1."""

    try:
        with path.open("rt", encoding="utf-8") as handle:
            for line in handle:
                fields = _split_taxdump_record(line)

                if len(fields) < 5 or fields[0] != "1":
                    continue

                if fields[3] != "scientific name":
                    continue

                if not fields[1]:
                    raise ResourceValidationError(
                        f"Empty scientific name for root taxid: {path}"
                    )

                return

    except (OSError, UnicodeError) as exc:
        raise ResourceValidationError(
            f"Cannot read taxonomy names: {path}: {exc}"
        ) from exc

    raise ResourceValidationError(
        f"Scientific name for root taxid 1 not found: {path}"
    )


def validate_taxdump(taxdump: Path) -> None:
    """Validate minimal NCBI-compatible taxonomy structure."""

    taxdump = Path(taxdump)

    if not taxdump.is_dir():
        raise ResourceValidationError(
            f"Taxdump is not an accessible directory: {taxdump}"
        )

    nodes = taxdump / "nodes.dmp"
    names = taxdump / "names.dmp"

    validate_reference_file(nodes)
    validate_reference_file(names)

    for filename in ("merged.dmp", "delnodes.dmp"):
        optional = taxdump / filename

        if optional.exists() or optional.is_symlink():
            validate_reference_file(
                optional,
                allow_empty=True,
            )

    _validate_root_node(nodes)
    _validate_root_name(names)


def validate_classify_resources(
    database: Path,
    taxdump: Path,
) -> None:
    """Validate reference resources required by Classify."""

    validate_reference_file(database)
    validate_taxdump(taxdump)
