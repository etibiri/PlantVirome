"""Transactional execution primitives for PlantVirome.

The transaction manages cache metadata and completion markers.

Scientific computations remain independent of this module.
Concurrent execution control is provided by execution locks.
"""

import os
import logging
import tempfile
import uuid

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .cache import (
    atomic_write_json,
    CacheDecision,
    SoftwareProvider,
    CacheError,
    build_cache_identity,
    build_cache_record,
    compare_identity,
    done_path,
    invalidate_cache,
    snapshot_outputs,
    validate_cache,
    write_cache,
)

from .config import Config
from .filesystem_visibility import refresh_transaction_visibility
from .locking import execution_lock

from .output_management import (
    OutputQuarantine,
    quarantine_outputs,
    discard_quarantine,
)

LOG = logging.getLogger(__name__)

from .execution_events import (
    ExecutionEventType,
    ExecutionObserver,
    emit_event,
)

from .dependencies import (
    is_configured,
    step_output_directory,
    step_resources,
)


# ============================================================
# EXECUTION ERRORS
# ============================================================

class ExecutionError(RuntimeError):
    """Base exception for transactional execution."""


class ExecutionBlockedError(ExecutionError):
    """Execution blocked by an invalid computational resource."""

    def __init__(self, decision: CacheDecision):

        self.decision = decision

        super().__init__(
            f"{decision.code}: {decision.message}"
        )


class InputChangedError(ExecutionError):
    """Computational dependencies changed during execution."""

    def __init__(self, decision: CacheDecision):

        self.decision = decision

        super().__init__(
            "Computational identity changed during execution: "
            f"{decision.code}: {decision.message}"
        )


class OutputValidationError(ExecutionError):
    """Required scientific outputs could not be validated."""


# ============================================================
# EXECUTION RESULT
# ============================================================

@dataclass(frozen=True)
class ExecutionResult:
    """Outcome of a transactional step execution."""

    step: str

    status: str

    executed: bool

    decision: CacheDecision

    output_directory: Path

    cache_record: dict[str, Any] | None = None


# ============================================================
# ATOMIC COMPLETION MARKER
# ============================================================

def publish_done(outdir: Path) -> Path:
    """Publish a completion marker using an atomic rename."""

    output = Path(outdir)

    output.mkdir(
        parents=True,
        exist_ok=True,
    )

    target = done_path(output)

    temporary = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=output,
            prefix=".done-tmp-",
            delete=False,
        ) as handle:

            temporary = Path(handle.name)

            handle.flush()

            os.fsync(handle.fileno())

        os.replace(
            temporary,
            target,
        )

    finally:

        if temporary is not None:

            temporary.unlink(
                missing_ok=True,
            )

    return target


# ============================================================
# TRANSACTIONAL EXECUTION
# ============================================================

def _execute_step_unlocked(
    step: str,
    cfg: Config,
    action: Callable[[], Any],
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads: list[Path] | None = None,
    samples: list[str] | None = None,
    threads: int | None = None,
    force: bool = False,
    implementation_revision: str | None = None,
    producer_attempt_id: str | None = None,
    observer: ExecutionObserver | None = None,
    software_provider: SoftwareProvider | None = None,
    require_provenance: bool = False,
) -> ExecutionResult:
    """Execute an analysis inside a cache metadata transaction.

    The action must not publish its own completion marker.

    A successful cache-enabled transaction publishes metadata
    first and the completion marker last.

    This function does not provide concurrency protection or
    atomic replacement of scientific output files.
    """

    output = step_output_directory(
        step,
        sampledir=sampledir,
        outdir=outdir,
    )

    context = {
        "sampledir": sampledir,
        "outdir": outdir,
        "reads": reads,
        "samples": samples,
    }

    identity_context = {
        **context,
        "threads": threads,
        "implementation_revision": implementation_revision,
        "software_provider": software_provider,
    }

    # --------------------------------------------------------
    # 1. CACHE DECISION
    # --------------------------------------------------------

    attempt_id = (
        producer_attempt_id or uuid.uuid4().hex
    )

    def notify(event_type, **payload):

        return emit_event(
            observer,
            event_type=event_type,
            step=step,
            attempt_id=attempt_id,
            output_directory=output,
            payload=payload,
        )

    if require_provenance and observer is None:
        raise ExecutionError(
            "Required provenance needs an execution observer"
        )

    decision = validate_cache(
        step,
        cfg,
        require_provenance=require_provenance,
        force=force,
        **identity_context,
    )

    notify(
        ExecutionEventType.DECISION,
        code=decision.code,
        message=decision.message,
        hit=decision.hit,
        blocking=decision.blocking,
        details=list(decision.details),
    )

    if decision.blocking:

        notify(
            ExecutionEventType.FAILED,
            code=decision.code,
            message=decision.message,
        )

        raise ExecutionBlockedError(decision)

    if decision.hit:

        notify(
            ExecutionEventType.SKIPPED,
            status="skipped_cached",
            code=decision.code,
        )

        return ExecutionResult(
            step=step,
            status="skipped_cached",
            executed=False,
            decision=decision,
            output_directory=output,
        )

    # --------------------------------------------------------
    # 2. BEGIN TRANSACTION
    # --------------------------------------------------------

    output.mkdir(
        parents=True,
        exist_ok=True,
    )

    invalidate_cache(output)

    cache_enabled = cfg.cache.enabled

    quarantine = OutputQuarantine()
    action_started = False

    try:

        # ----------------------------------------------------
        # 3. FREEZE PRE-EXECUTION IDENTITY
        # ----------------------------------------------------

        before = build_cache_identity(
            step,
            cfg,
            **identity_context,
        )

        resources = step_resources(
            step,
            cfg,
            **context,
        )

        # ----------------------------------------------------
        # 4. EXECUTE SCIENTIFIC ACTION
        # ----------------------------------------------------

        notify(
            ExecutionEventType.STARTED,
            cache_enabled=cache_enabled,
            decision_code=decision.code,
            software_identity=before["software"],
        )

        # Isolate previous scientific results so they cannot
        # satisfy the validation of a new execution.
        quarantine = quarantine_outputs(
            step,
            output,
        )

        if step == "species":
            atomic_write_json(output / ".species_state.json", {
                "status": "pending", "attempt": attempt_id,
            })

        action_started = True
        action()

        notify(
            ExecutionEventType.ACTION_COMPLETED,
        )

        # Reject a scientific action that publishes completion
        # prematurely. Step functions must be adapted before
        # integration with this execution layer.
        if done_path(output).exists():

            raise ExecutionError(
                "Scientific action published .done "
                "before transaction completion"
            )

        # ----------------------------------------------------
        # 5. VERIFY INPUT STABILITY
        # ----------------------------------------------------

        after = build_cache_identity(
            step,
            cfg,
            **identity_context,
        )

        stability = compare_identity(
            before,
            after,
        )

        if not stability.hit:

            raise InputChangedError(
                stability
            )

        # ----------------------------------------------------
        # 6. VERIFY AND PUBLISH OUTPUT STATE
        # ----------------------------------------------------

        record = None

        try:

            if cache_enabled:

                record = build_cache_record(
                    before,
                    resources,
                    producer_attempt_id=attempt_id,
                )

            else:

                snapshot_outputs(
                    resources,
                    cfg.cache.fingerprint_mode,
                )

        except CacheError as exc:

            raise OutputValidationError(
                f"Output validation failed: {exc}"
            ) from exc

        # ----------------------------------------------------
        # 7. COMMIT TRANSACTION
        # ----------------------------------------------------

        notify(
            ExecutionEventType.VALIDATED,
            cache_key=(
                record["cache_key"]
                if record is not None
                else None
            ),
            status=(
                "success"
                if is_configured(step, cfg)
                else "skipped_unconfigured"
            ),
        )

        if record is not None:

            record["provenance_required"] = require_provenance

            write_cache(
                output,
                record,
            )

        publish_done(output)

        notify(
            ExecutionEventType.COMMITTED,
            cache_enabled=cache_enabled,
            cache_key=(
                record["cache_key"]
                if record is not None
                else None
            ),
        )

        if step == "species":
            atomic_write_json(output / ".species_state.json", {
                "status": "committed", "attempt": attempt_id,
                "configured": is_configured(step, cfg), "cached": cache_enabled,
            })

        # The scientific transaction is committed.
        # Cleanup failures are reported without discarding
        # otherwise valid scientific results.
        try:

            discard_quarantine(quarantine)

        except Exception as exc:

            LOG.warning(
                "Cannot remove quarantine %s: %s",
                quarantine.directory,
                exc,
            )

        status = (
            "success"
            if is_configured(step, cfg)
            else "skipped_unconfigured"
        )

        return ExecutionResult(
            step=step,
            status=status,
            executed=True,
            decision=decision,
            output_directory=output,
            cache_record=record,
        )

    # --------------------------------------------------------
    # 8. ROLLBACK COMPLETION METADATA
    # --------------------------------------------------------

    except BaseException as exc:

        invalidate_cache(output)

        # Legacy readers open the table without checking the completion marker.
        # Do not move prior results if preflight or initial quarantine failed.
        if step == "species" and action_started:
            try:
                quarantine_outputs(step, output)
            except Exception:
                LOG.exception("Failed to isolate uncommitted Species outputs")

        try:

            notify(
                ExecutionEventType.FAILED,
                error_type=type(exc).__name__,
                message=str(exc)[:2000],
            )

        except BaseException:

            # Preserve the original execution error
            # if failure reporting also fails.
            pass

        raise



def execute_step(
    step: str,
    cfg: Config,
    action: Callable[[], Any],
    *,
    sampledir: Path | None = None,
    outdir: Path | None = None,
    reads: list[Path] | None = None,
    samples: list[str] | None = None,
    threads: int | None = None,
    force: bool = False,
    implementation_revision: str | None = None,
    producer_attempt_id: str | None = None,
    observer: ExecutionObserver | None = None,
    software_provider: SoftwareProvider | None = None,
    require_provenance: bool = False,
) -> ExecutionResult:
    """Execute an analysis under an exclusive inter-process lock.

    Cache validation, scientific execution, provenance publication
    and transaction cleanup are protected by the same lock.
    """

    output = step_output_directory(
        step,
        sampledir=sampledir,
        outdir=outdir,
    )

    with execution_lock(
        output,
        timeout=cfg.locking.timeout_seconds,
        poll_interval=cfg.locking.poll_interval_seconds,
    ):
        refresh_transaction_visibility(
            output,
            missing_ok=False,
        )

        return _execute_step_unlocked(
            step,
            cfg,
            action,
            sampledir=sampledir,
            outdir=outdir,
            reads=reads,
            samples=samples,
            threads=threads,
            force=force,
            implementation_revision=implementation_revision,
            producer_attempt_id=producer_attempt_id,
            observer=observer,
            software_provider=software_provider,
            require_provenance=require_provenance,
        )
