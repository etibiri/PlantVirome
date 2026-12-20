"""Smart cache identity and validation for PlantVirome.

Cache validity is independent of provenance recording.

This module evaluates cache records without executing scientific
pipeline steps. Execution orchestration and concurrency control
are implemented separately.
"""

import json
import os
import tempfile

from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from collections.abc import Callable

from . import __version__
from .config import Config

from .dependencies import (
    StepResources,
    configuration_projection,
    is_configured,
    step_output_directory,
    step_resources,
)

from .fingerprint import (
    canonical_digest,
    fingerprint,
    inventory,
)


CACHE_SCHEMA_VERSION = 1

SoftwareProvider = Callable[
    [str, Config],
    dict[str, Any],
]

CACHE_FILENAME = ".cache.json"

DONE_FILENAME = ".done"


# ============================================================
# CACHE DECISION
# ============================================================

@dataclass(frozen=True)
class CacheDecision:
    """Represent a cache validation decision."""

    hit: bool

    code: str

    message: str

    blocking: bool = False

    details: tuple[str, ...] = ()


class CacheError(RuntimeError):
    """Raised when a valid cache record cannot be constructed."""


class CacheResourceError(CacheError):
    """A required computational resource is unavailable."""

    def __init__(self, code: str, message: str):

        super().__init__(message)

        self.code = code


def hit(message: str = "Cache is valid") -> CacheDecision:

    return CacheDecision(
        hit=True,
        code="CACHE_HIT",
        message=message,
    )


def miss(
    code: str,
    message: str,
    *,
    blocking: bool = False,
    details: tuple[str, ...] = (),
) -> CacheDecision:

    return CacheDecision(
        hit=False,
        code=code,
        message=message,
        blocking=blocking,
        details=details,
    )


# ============================================================
# FILESYSTEM LOCATIONS
# ============================================================

def cache_path(outdir: Path) -> Path:

    return Path(outdir) / CACHE_FILENAME


def done_path(outdir: Path) -> Path:

    return Path(outdir) / DONE_FILENAME


def utc_now() -> str:

    return datetime.now(timezone.utc).isoformat()


# ============================================================
# FILE SNAPSHOTS
# ============================================================

def snapshot_files(
    paths,
    mode: str,
    *,
    optional: bool = False,
    missing_code: str = "INPUT_MISSING",
) -> list[dict[str, Any]]:
    """Fingerprint regular files while preserving input order.

    Empty regular files are valid resources.

    Missing optional files are represented explicitly.
    Unreadable optional files are not silently accepted.
    """

    rows = []

    for path in paths:

        row = fingerprint(Path(path), mode)

        state = row.get("state")

        if state == "present":

            rows.append(row)

        elif optional and state == "missing":

            rows.append(row)

        else:

            raise CacheResourceError(
                missing_code,
                f"Unavailable resource: {path} ({state})",
            )

    return rows


def snapshot_databases(
    paths,
    mode: str,
) -> list[dict[str, Any]]:
    """Fingerprint database files and directory inventories."""

    rows = []

    for path in paths:

        path = Path(path)

        records = inventory(path, mode)

        if not records:

            raise CacheResourceError(
                "DATABASE_MISSING",
                f"Empty database inventory: {path}",
            )

        for record in records:

            if record.get("state") != "present":

                raise CacheResourceError(
                    "DATABASE_MISSING",
                    f"Invalid database resource: {record}",
                )

        rows.append({
            "path": str(path.absolute()),
            "files": records,
        })

    return rows


# ============================================================
# SOFTWARE IDENTITY
# ============================================================

def software_identity(
    *,
    implementation_revision: str | None = None,
) -> dict[str, Any]:
    """Describe the current PlantVirome implementation.

    External executable and installed dependency identities will
    be added during execution-layer integration.
    """

    return {
        "plantvirome_version": __version__,
        "implementation_revision": implementation_revision,
    }


def resolve_software_identity(
    step: str,
    cfg: Config,
    provider: SoftwareProvider | None = None,
    implementation_revision: str | None = None,
) -> dict[str, Any]:
    """Resolve software identity with explicit failure semantics."""

    if provider is None:

        return software_identity(
            implementation_revision=implementation_revision,
        )

    try:

        identity = provider(step, cfg)

        if not isinstance(identity, dict) or not identity:

            raise ValueError(
                "Software identity must be a non-empty dictionary"
            )

        # Ensure the identity can be canonically serialized.
        canonical_digest(identity)

        return identity

    except Exception as exc:

        raise CacheResourceError(
            "SOFTWARE_UNAVAILABLE",
            f"Cannot establish software identity: {exc}",
        ) from exc


# ============================================================
# COMPUTATIONAL IDENTITY
# ============================================================

def build_cache_identity(
    step: str,
    cfg: Config,
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads: list[Path] | None = None,
    samples: list[str] | None = None,
    threads: int | None = None,
    implementation_revision: str | None = None,
    software_provider: SoftwareProvider | None = None,
) -> dict[str, Any]:
    """Build a deterministic computational identity."""

    mode = cfg.cache.fingerprint_mode

    resources = step_resources(
        step,
        cfg,
        sampledir=sampledir,
        outdir=outdir,
        reads=reads,
        samples=samples,
    )

    if resources.missing_database_keys:

        raise CacheResourceError(
            "DATABASE_MISSING",
            "Missing database configuration: "
            + ", ".join(resources.missing_database_keys),
        )

    if step == "qc" and not resources.required_inputs:

        raise CacheResourceError(
            "NO_INPUT_FILES",
            "No FASTQ input files discovered",
        )

    if step == "diversity" and not resources.samples:

        raise CacheResourceError(
            "NO_INPUT_FILES",
            "No cohort samples selected",
        )

    projection = configuration_projection(
        step,
        cfg,
        threads=threads,
    )

    # Dictionary insertion order is scientifically relevant for
    # satellite groups because equal-scoring hits may be resolved
    # according to their iteration order.
    if step == "satellite":

        projection["group_order"] = list(
            cfg.satellite.groups
        )

    required_inputs = snapshot_files(
        resources.required_inputs,
        mode,
    )

    optional_inputs = snapshot_files(
        resources.optional_inputs,
        mode,
        optional=True,
    )

    databases = snapshot_databases(
        resources.databases,
        mode,
    )

    identity = {
        "schema_version": CACHE_SCHEMA_VERSION,

        "step": step,

        "sample_id": (
            None
            if step == "diversity"
            else Path(sampledir).name
        ),

        "fingerprint_mode": mode,

        "software": resolve_software_identity(
            step,
            cfg,
            provider=software_provider,
            implementation_revision=implementation_revision,
        ),

        "configuration": projection,

        "configuration_sha256": canonical_digest(
            projection
        ),

        "required_inputs": required_inputs,

        "optional_inputs": optional_inputs,

        "databases": databases,

        "samples": list(resources.samples),
    }

    return identity


def cache_key(identity: dict[str, Any]) -> str:
    """Calculate the deterministic cache identity digest."""

    return canonical_digest(identity)


# ============================================================
# OUTPUT SNAPSHOTS
# ============================================================

def snapshot_outputs(
    resources: StepResources,
    mode: str,
) -> dict[str, Any]:
    """Fingerprint required and conditional outputs."""

    required = snapshot_files(
        resources.required_outputs,
        mode,
        missing_code="OUTPUT_MISSING",
    )

    conditional = snapshot_files(
        resources.conditional_outputs,
        mode,
        optional=True,
        missing_code="OUTPUT_MISSING",
    )

    return {
        "required": required,
        "conditional": conditional,
    }


# ============================================================
# CACHE RECORD CONSTRUCTION
# ============================================================

def build_cache_record(
    identity: dict[str, Any],
    resources: StepResources,
    *,
    producer_attempt_id: str | None = None,
) -> dict[str, Any]:
    """Construct a cache record from a successful execution."""

    mode = identity["fingerprint_mode"]

    outputs = snapshot_outputs(
        resources,
        mode,
    )

    return {
        "schema_version": CACHE_SCHEMA_VERSION,

        "status": "complete",

        "created_at": utc_now(),

        "cache_key": cache_key(identity),

        "identity": identity,

        "outputs": outputs,

        "outputs_sha256": canonical_digest(outputs),

        "producer_attempt_id": producer_attempt_id,
    }


# ============================================================
# ATOMIC JSON STORAGE
# ============================================================

def atomic_write_json(
    path: Path,
    data: dict[str, Any],
) -> None:
    """Write JSON atomically using a same-directory temporary file."""

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    temporary = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=".cache-tmp-",
            delete=False,
        ) as handle:

            temporary = Path(handle.name)

            json.dump(
                data,
                handle,
                indent=2,
                ensure_ascii=False,
                allow_nan=False,
            )

            handle.write("\n")

            handle.flush()

            os.fsync(handle.fileno())

        os.replace(
            temporary,
            path,
        )

    finally:

        if temporary is not None:

            temporary.unlink(missing_ok=True)


def write_cache(
    outdir: Path,
    record: dict[str, Any],
) -> Path:
    """Persist a cache record without creating a done marker."""

    path = cache_path(outdir)

    atomic_write_json(
        path,
        record,
    )

    return path


def load_cache(
    outdir: Path,
) -> dict[str, Any] | None:
    """Load cache metadata or return None if absent."""

    path = cache_path(outdir)

    if path.is_symlink():
        raise CacheError(f"Unexpected cache symbolic link: {path}")

    try:

        with path.open(
            encoding="utf-8"
        ) as handle:

            record = json.load(handle)

    except FileNotFoundError:

        return None

    except (OSError, ValueError) as exc:

        raise CacheError(
            f"Cannot read cache: {path}"
        ) from exc

    if not isinstance(record, dict):

        raise CacheError(
            f"Cache is not a JSON object: {path}"
        )

    return record


# ============================================================
# CACHE RECORD INTEGRITY
# ============================================================

def validate_record_structure(
    record: dict[str, Any],
) -> CacheDecision | None:
    """Reject incomplete or internally inconsistent records."""

    if record.get("schema_version") != CACHE_SCHEMA_VERSION:

        return miss(
            "SCHEMA_CHANGED",
            "Unsupported cache schema version",
        )

    if record.get("status") != "complete":

        return miss(
            "INCOMPLETE",
            "Cache record is not complete",
        )

    try:

        identity = record["identity"]

        outputs = record["outputs"]

        if not isinstance(identity, dict):

            raise TypeError("Invalid identity")

        if not isinstance(outputs, dict):

            raise TypeError("Invalid outputs")

        if identity.get("schema_version") != CACHE_SCHEMA_VERSION:

            raise ValueError("Invalid identity schema")

        if identity["fingerprint_mode"] not in {
            "fast",
            "sha256",
        }:

            raise ValueError("Invalid fingerprint mode")

        if not isinstance(outputs["required"], list):

            raise TypeError("Invalid required outputs")

        if not isinstance(outputs["conditional"], list):

            raise TypeError("Invalid conditional outputs")

        if record["cache_key"] != cache_key(identity):

            raise ValueError("Cache key mismatch")

        if record["outputs_sha256"] != canonical_digest(outputs):

            raise ValueError("Output snapshot digest mismatch")

    except (KeyError, TypeError, ValueError) as exc:

        return miss(
            "CACHE_INVALID",
            f"Invalid cache record: {exc}",
        )

    return None


# ============================================================
# IDENTITY COMPARISON
# ============================================================

def compare_identity(
    previous: dict[str, Any],
    current: dict[str, Any],
) -> CacheDecision:
    """Compare identities and explain the first difference."""

    comparisons = (
        (
            "schema_version",
            "SCHEMA_CHANGED",
            "Cache schema changed",
        ),
        (
            "step",
            "CACHE_INVALID",
            "Pipeline step differs",
        ),
        (
            "sample_id",
            "CACHE_INVALID",
            "Sample identifier differs",
        ),
        (
            "fingerprint_mode",
            "MODE_CHANGED",
            "Fingerprint mode changed",
        ),
        (
            "software",
            "SOFTWARE_CHANGED",
            "Software identity changed",
        ),
        (
            "configuration",
            "CONFIG_CHANGED",
            "Scientific configuration changed",
        ),
        (
            "samples",
            "SAMPLES_CHANGED",
            "Cohort composition or order changed",
        ),
        (
            "required_inputs",
            "INPUT_CHANGED",
            "Required input files changed",
        ),
        (
            "optional_inputs",
            "INPUT_CHANGED",
            "Optional input files changed",
        ),
        (
            "databases",
            "DATABASE_CHANGED",
            "Database or reference identity changed",
        ),
    )

    for field, code, message in comparisons:

        if previous.get(field) != current.get(field):

            return miss(
                code,
                message,
                details=(field,),
            )

    if cache_key(previous) != cache_key(current):

        return miss(
            "CACHE_INVALID",
            "Unrecognized cache identity difference",
        )

    return hit()


# ============================================================
# OUTPUT VALIDATION
# ============================================================

def verify_outputs(
    previous: dict[str, Any],
    resources: StepResources,
    mode: str,
) -> CacheDecision:
    """Verify recorded results against their current fingerprints."""

    try:

        current = snapshot_outputs(
            resources,
            mode,
        )

    except CacheResourceError as exc:

        return miss(
            "OUTPUT_MISSING",
            str(exc),
        )

    for category in ("required", "conditional"):

        before = previous.get(category)

        after = current[category]

        if not isinstance(before, list):

            return miss(
                "CACHE_INVALID",
                f"Invalid output category: {category}",
            )

        if before != after:

            previous_present = {
                row["path"]
                for row in before
                if isinstance(row, dict)
                and row.get("state") == "present"
                and "path" in row
            }

            current_present = {
                row["path"]
                for row in after
                if row.get("state") == "present"
            }

            removed = previous_present - current_present

            if removed:

                return miss(
                    "OUTPUT_MISSING",
                    "Previously recorded outputs are missing",
                    details=tuple(sorted(removed)),
                )

            return miss(
                "OUTPUT_CHANGED",
                f"Output fingerprints changed: {category}",
            )

    return hit()


# ============================================================
# MAIN CACHE DECISION
# ============================================================

def _validate_cache_content(
    step: str,
    cfg: Config,
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads: list[Path] | None = None,
    samples: list[str] | None = None,
    threads: int | None = None,
    force: bool = False,
    implementation_revision: str | None = None,
    software_provider: SoftwareProvider | None = None,
) -> CacheDecision:
    """Evaluate whether an existing cache may be reused.

    This function does not modify files or execute pipeline steps.
    """

    output = step_output_directory(
        step,
        sampledir=sampledir,
        outdir=outdir,
    )

    if not cfg.cache.enabled:

        return miss(
            "CACHE_DISABLED",
            "Smart cache is disabled",
        )

    # Validate resources before authorizing execution or reuse.
    try:

        current = build_cache_identity(
            step,
            cfg,
            sampledir=sampledir,
            outdir=outdir,
            reads=reads,
            samples=samples,
            threads=threads,
            implementation_revision=implementation_revision,
            software_provider=software_provider,
        )

    except CacheResourceError as exc:

        return miss(
            exc.code,
            str(exc),
            blocking=True,
        )

    except (OSError, RuntimeError) as exc:

        return miss(
            "INPUT_MISSING",
            f"Resource discovery failed: {exc}",
            blocking=True,
        )

    if force:

        return miss(
            "FORCED",
            "Re-execution explicitly requested",
        )

    try:

        previous = load_cache(output)

    except CacheError as exc:

        return miss(
            "CACHE_INVALID",
            str(exc),
        )

    marker_exists = done_path(output).is_file()

    if previous is None:

        if marker_exists:

            if cfg.cache.legacy_policy == "error":

                return miss(
                    "LEGACY_ERROR",
                    "Legacy completion marker has no cache metadata",
                    blocking=True,
                )

            return miss(
                "LEGACY_CACHE",
                "Legacy completion marker requires rebuilding",
            )

        return miss(
            "CACHE_MISSING",
            "No existing cache record",
        )

    if not marker_exists:

        return miss(
            "INCOMPLETE",
            "Completion marker is missing",
        )

    invalid = validate_record_structure(previous)

    if invalid is not None:

        return invalid

    decision = compare_identity(
        previous["identity"],
        current,
    )

    if not decision.hit:

        return decision

    resources = step_resources(
        step,
        cfg,
        sampledir=sampledir,
        outdir=outdir,
        reads=reads,
        samples=samples,
    )

    # Direct consumers use file presence. A disabled step cannot
    # reuse its empty cache if an old table has been restored.
    if step == "species" and not is_configured(step, cfg):
        if os.path.lexists(output / "species.tsv"):
            return miss(
                "UNEXPECTED_OUTPUT",
                "Disabled Species step has a stale species.tsv",
            )

    # Required outputs must exist even if detailed output
    # fingerprint verification is disabled.
    for path in resources.required_outputs:

        if not path.is_file():

            return miss(
                "OUTPUT_MISSING",
                f"Required output is missing: {path}",
            )

    if step == "species":
        from .reconciliation import read_record
        state, check = read_record(output / ".species_state.json")
        if (not check.valid or state.get("status") != "committed"
                or state.get("cached") is not True
                or state.get("configured") is not is_configured(step, cfg)
                or state.get("attempt") != previous.get("producer_attempt_id")):
            return miss("TRANSACTION_INCOMPLETE", "Species publication incomplete")

    if cfg.cache.verify_outputs:

        decision = verify_outputs(
            previous["outputs"],
            resources,
            cfg.cache.fingerprint_mode,
        )

        if not decision.hit:

            return decision

    return hit()


# ============================================================
# INVALIDATION
# ============================================================

def invalidate_cache(outdir: Path) -> None:
    """Invalidate completion metadata without deleting results.

    Execution locking must be handled by the orchestration layer.
    """

    done_path(outdir).unlink(missing_ok=True)

    cache_path(outdir).unlink(missing_ok=True)



def validate_cache(
    step: str,
    cfg: Config,
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads=None,
    samples=None,
    threads: int | None = None,
    force: bool = False,
    implementation_revision: str | None = None,
    software_provider: SoftwareProvider | None = None,
    require_provenance: bool = False,
) -> CacheDecision:
    """Validate scientific cache content and transaction metadata."""

    from .filesystem_visibility import (
        FilesystemVisibilityError,
        refresh_transaction_visibility,
    )
    from .reconciliation import reconcile_transaction

    output = step_output_directory(
        step,
        sampledir=sampledir,
        outdir=outdir,
    )

    try:
        refresh_transaction_visibility(
            output,
            missing_ok=True,
        )

    except FilesystemVisibilityError as exc:
        return miss(
            "FILESYSTEM_VISIBILITY_ERROR",
            str(exc),
            blocking=True,
        )

    decision = _validate_cache_content(
        step,
        cfg,
        sampledir=sampledir,
        outdir=outdir,
        reads=reads,
        samples=samples,
        threads=threads,
        force=force,
        implementation_revision=implementation_revision,
        software_provider=software_provider,
    )

    if not decision.hit:
        return decision

    try:
        record = load_cache(output)
    except CacheError as exc:
        return miss(
            "CACHE_INVALID",
            str(exc),
        )

    if record is None:
        return miss(
            "TRANSACTION_INCOMPLETE",
            "Cache record disappeared during validation",
        )

    result = reconcile_transaction(
        output,
        record,
        require_provenance=require_provenance,
    )

    if not result.valid:
        return miss(
            result.code,
            result.message,
        )

    return decision
