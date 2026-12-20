"""Read the Species table under the producer lock, including after a crash."""

import os
from contextlib import contextmanager
from pathlib import Path

from .cache import load_cache, validate_record_structure
from .filesystem_visibility import refresh_transaction_visibility
from .fingerprint import fingerprint
from .locking import execution_lock, lock_path
from .reconciliation import read_record, reconcile_transaction


def _check(out: Path, table: Path) -> None:
    marker = out / ".done"
    state, result = read_record(out / ".species_state.json")
    if not result.valid or state.get("status") != "committed":
        raise RuntimeError("Species publication incomplete; rerun Species")
    if not marker.is_file() or marker.is_symlink():
        raise RuntimeError("Species completion marker missing or invalid")
    if state.get("configured") is False and not os.path.lexists(table):
        return
    if state.get("configured") is not True or table.is_symlink() or not table.is_file():
        raise RuntimeError("Species output missing or unexpected")
    if state.get("cached") is False:
        return
    record = load_cache(out)
    if not record or validate_record_structure(record) is not None:
        raise RuntimeError("Species cache missing or invalid")
    if record.get("producer_attempt_id") != state.get("attempt"):
        raise RuntimeError("Species producer mismatch")
    if not reconcile_transaction(out, record).valid:
        raise RuntimeError("Species provenance inconsistent")
    mode = record["identity"]["fingerprint_mode"]
    if record["outputs"]["required"] != [fingerprint(table, mode)]:
        raise RuntimeError("Species table differs from committed output")


@contextmanager
def species_table(sampledir: Path):
    """Hold the writer lock until the consumer finishes reading the table."""
    out = sampledir / "species"
    table = out / "species.tsv"
    if not out.exists():
        yield None
        return
    # Preserve standalone tables from before the transaction migration.
    if not any(os.path.lexists(p) for p in (
        lock_path(out), out / ".species_state.json", out / ".cache.json"
    )):
        if table.is_symlink():
            raise RuntimeError("Unexpected Species table link")
        yield table if table.is_file() else None
        return
    with execution_lock(out):
        refresh_transaction_visibility(out, missing_ok=False)
        _check(out, table)
        yield table if table.is_file() else None
