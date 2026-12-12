"""Structured execution events for PlantVirome.

Execution observers provide a generic interface between the
transactional execution layer and provenance recording.

This module does not perform scientific computations, cache
validation or filesystem operations.
"""

from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any, Protocol


# ============================================================
# EVENT SCHEMA
# ============================================================

EXECUTION_EVENT_SCHEMA_VERSION = 1


class ExecutionEventType(str, Enum):
    """Supported transactional execution events."""

    DECISION = "decision"
    STARTED = "started"
    ACTION_COMPLETED = "action_completed"
    VALIDATED = "validated"
    COMMITTED = "committed"
    FAILED = "failed"
    SKIPPED = "skipped"


def utc_now() -> str:
    """Return a timezone-aware UTC timestamp."""

    return datetime.now(timezone.utc).isoformat()


# ============================================================
# EXECUTION EVENT
# ============================================================

@dataclass(frozen=True)
class ExecutionEvent:
    """Describe an execution lifecycle event."""

    event_type: ExecutionEventType

    step: str

    attempt_id: str

    output_directory: Path

    timestamp: str = field(default_factory=utc_now)

    payload: dict[str, Any] = field(
        default_factory=dict
    )

    schema_version: int = (
        EXECUTION_EVENT_SCHEMA_VERSION
    )

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible event representation."""

        return {
            "schema_version": self.schema_version,

            "event_type": self.event_type.value,

            "step": self.step,

            "attempt_id": self.attempt_id,

            "output_directory": str(
                self.output_directory.absolute()
            ),

            "timestamp": self.timestamp,

            "payload": dict(self.payload),
        }


# ============================================================
# OBSERVER INTERFACE
# ============================================================

class ExecutionObserver(Protocol):
    """Callable interface for execution lifecycle observers."""

    def __call__(
        self,
        event: ExecutionEvent,
    ) -> None:
        ...


class NullObserver:
    """Observer that intentionally ignores all events."""

    def __call__(
        self,
        event: ExecutionEvent,
    ) -> None:

        return None


# ============================================================
# EVENT DISPATCH
# ============================================================

def emit_event(
    observer: ExecutionObserver | None,
    *,
    event_type: ExecutionEventType,
    step: str,
    attempt_id: str,
    output_directory: Path,
    payload: dict[str, Any] | None = None,
) -> ExecutionEvent:
    """Construct and dispatch an execution event.

    Observer errors are intentionally propagated.

    Critical provenance failures must not silently produce
    a supposedly validated scientific execution.
    """

    event = ExecutionEvent(
        event_type=event_type,

        step=step,

        attempt_id=attempt_id,

        output_directory=Path(
            output_directory
        ),

        payload=dict(
            payload or {}
        ),
    )

    if observer is not None:

        observer(event)

    return event
