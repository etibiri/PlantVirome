"""Cross-validation of persistent transaction metadata.

Reconciliation is deliberately read-only. It never repairs,
deletes or publishes scientific results.

An incomplete transaction must be recomputed rather than
silently promoted to a successful execution.
"""

import json
import re

from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ReconciliationResult:
    """Result of persistent metadata consistency checks."""

    valid: bool
    code: str
    message: str


def valid_result() -> ReconciliationResult:
    return ReconciliationResult(
        True,
        "TRANSACTION_VALID",
        "Transaction metadata is consistent",
    )


def invalid_result(
    code: str,
    message: str,
) -> ReconciliationResult:
    return ReconciliationResult(
        False,
        code,
        message,
    )


def read_record(
    path: Path,
) -> tuple[dict[str, Any] | None, ReconciliationResult]:
    """Read a JSON metadata record without changing the filesystem."""

    if path.is_symlink():
        return None, invalid_result(
            "PROVENANCE_INVALID",
            f"Unexpected metadata symbolic link: {path}",
        )

    if not path.is_file():
        return None, invalid_result(
            "PROVENANCE_MISSING",
            f"Required metadata is missing: {path}",
        )

    try:
        record = json.loads(
            path.read_text(encoding="utf-8")
        )
    except (OSError, ValueError) as exc:
        return None, invalid_result(
            "PROVENANCE_INVALID",
            f"Cannot read metadata {path}: {exc}",
        )

    if not isinstance(record, dict):
        return None, invalid_result(
            "PROVENANCE_INVALID",
            f"Metadata is not a JSON object: {path}",
        )

    return record, valid_result()


def reconcile_transaction(
    outdir: Path,
    cache_record: dict[str, Any],
    *,
    require_provenance: bool = False,
) -> ReconciliationResult:
    """Check consistency between cache and producing provenance.

    Cache content and scientific output fingerprints must be
    validated separately by the cache engine.
    """

    outdir = Path(outdir)

    marker = outdir / ".done"

    if marker.is_symlink() or not marker.is_file():
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Completion marker is absent or invalid",
        )

    if not isinstance(cache_record, dict):
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Invalid cache record",
        )

    if cache_record.get("status") != "complete":
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Cache record is not complete",
        )

    policy = cache_record.get(
        "provenance_required",
        False,
    )

    if not isinstance(policy, bool):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Invalid provenance policy",
        )

    if not (policy or require_provenance):
        return valid_result()

    attempt_id = cache_record.get(
        "producer_attempt_id"
    )

    if (
        not isinstance(attempt_id, str)
        or not re.fullmatch(
            r"[A-Za-z0-9_-]{1,128}",
            attempt_id,
        )
    ):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Invalid producer attempt identifier",
        )

    history = outdir / ".provenance"

    if history.is_symlink():
        return invalid_result(
            "PROVENANCE_INVALID",
            "Provenance history is a symbolic link",
        )

    record, result = read_record(
        history / f"{attempt_id}.json"
    )

    if not result.valid:
        return result

    identity = cache_record.get("identity")

    if not isinstance(identity, dict):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Missing computational identity",
        )

    cache_info = record.get("cache")

    transaction = record.get("transaction")

    if (
        not isinstance(cache_info, dict)
        or not isinstance(transaction, dict)
    ):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Invalid provenance metadata structure",
        )

    if record.get("schema_version") != 1:
        return invalid_result(
            "PROVENANCE_INVALID",
            "Unsupported provenance schema",
        )

    if record.get("attempt_id") != attempt_id:
        return invalid_result(
            "PROVENANCE_INVALID",
            "Producer attempt identifiers differ",
        )

    if record.get("step") != identity.get("step"):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Producer step identifiers differ",
        )

    if record.get("sample_id") != identity.get("sample_id"):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Producer sample identifiers differ",
        )

    if cache_info.get("cache_key") != cache_record.get("cache_key"):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Cache and provenance keys differ",
        )

    if (
        record.get("software_identity")
        != identity.get("software")
    ):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Software identities differ",
        )

    configuration = identity.get("configuration")

    if not isinstance(configuration, dict):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Missing configuration projection",
        )

    configured = configuration.get("configured")

    if not isinstance(configured, bool):
        return invalid_result(
            "PROVENANCE_INVALID",
            "Missing step configuration status",
        )

    expected_status = (
        "success"
        if configured
        else "skipped_unconfigured"
    )

    if record.get("status") != expected_status:
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Producing attempt did not finish successfully",
        )

    if transaction.get("state") != "committed":
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Producing transaction is not committed",
        )

    if record.get("done_marker_present") is not True:
        return invalid_result(
            "TRANSACTION_INCOMPLETE",
            "Provenance does not confirm completion",
        )

    # Unconfigured optional steps do not publish a new
    # scientific producer record.
    if not configured:
        return valid_result()

    producer, result = read_record(
        outdir / "provenance.json"
    )

    if not result.valid:
        return result

    if producer != record:
        return invalid_result(
            "PROVENANCE_INVALID",
            "Latest producer and attempt history differ",
        )

    return valid_result()
