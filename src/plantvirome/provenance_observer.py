"""Provenance adapter for transactional PlantVirome execution.

The observer records decisions and lifecycle events emitted by
the execution layer without independently evaluating cache validity.
"""

import time

from contextlib import contextmanager
from pathlib import Path
from typing import Any

from . import __version__

from .cache import load_cache

from .config import Config

from .dependencies import (
    effective_threads,
    is_configured,
    step_resources,
)

from .execution_events import (
    ExecutionEvent,
    ExecutionEventType,
)

from .fingerprint import (
    canonical_digest,
    fingerprint,
)

from .provenance import (
    LOG,
    _ACTIVE,
    _RUN,
    atomic_json,
    environment,
    now,
    output_files,
    snapshot,
    source_revision,
)


# ============================================================
# PROVENANCE OBSERVER
# ============================================================

class ProvenanceObserver:
    """Persist provenance for one transactional execution attempt."""

    def __init__(
        self,
        step: str,
        cfg: Config,
        *,
        sampledir: Path | None = None,
        outdir: Path | None = None,
        reads: list[Path] | None = None,
        samples: list[str] | None = None,
        threads: int | None = None,
        force: bool = False,
    ):

        self.step = step

        self.cfg = cfg

        self.options = cfg.provenance

        self.context = {
            "sampledir": sampledir,
            "outdir": outdir,
            "reads": reads,
            "samples": samples,
        }

        self.threads = effective_threads(
            cfg,
            threads,
        )

        self.force = force

        self.record: dict[str, Any] | None = None

        self.path: Path | None = None

        self.output: Path | None = None

        self.started = time.monotonic()

        self.before_outputs = {}

        self.previous_producer = None

        self.producer_replaced = False

    # --------------------------------------------------------
    # RECORD INITIALIZATION
    # --------------------------------------------------------

    def initialize(
        self,
        event: ExecutionEvent,
    ) -> None:

        self.output = event.output_directory

        self.path = (
            self.output
            / ".provenance"
            / f"{event.attempt_id}.json"
        )

        cfg = self.cfg

        effective = cfg.model_dump(mode="json")

        effective["threads"] = self.threads

        sampledir = self.context["sampledir"]

        self.started = time.monotonic()

        self.record = {
            "schema_version": 1,

            "run_id": (
                _RUN.get()
                or event.attempt_id
            ),

            "attempt_id": event.attempt_id,

            "step": self.step,

            "sample_id": (
                None
                if self.step == "diversity"
                else Path(sampledir).name
            ),

            "samples_requested": (
                self.context["samples"]
            ),

            "plantvirome_version": __version__,

            "source_revision": source_revision(),

            "started_at": event.timestamp,

            "status": "running",

            "force": self.force,

            "cwd": str(Path.cwd()),

            "input_semantics": (
                "declared candidate dependencies, "
                "not observed file accesses"
            ),

            "commands": [],

            "tool_versions": {},

            "fingerprint_mode": (
                self.options.fingerprint_mode
            ),

            "environment": (
                environment()
                if self.options.record_environment
                else None
            ),

            "warnings": [],

            "effective_configuration": effective,

            "configuration_sha256": (
                canonical_digest(effective)
            ),

            "cache": {
                "fingerprint_mode": (
                    cfg.cache.fingerprint_mode
                ),
            },

            "transaction": {
                "state": "initialized",
            },

            "events": [],
        }

    # --------------------------------------------------------
    # FILE PERSISTENCE
    # --------------------------------------------------------

    def persist(self) -> None:

        if self.record is None:
            raise RuntimeError(
                "Provenance record not initialized"
            )

        atomic_json(
            self.path,
            self.record,
        )

    def finish(
        self,
        status: str,
        *,
        done: bool,
    ) -> None:

        self.record.update(
            status=status,

            finished_at=now(),

            duration_seconds=(
                time.monotonic()
                - self.started
            ),

            done_marker_present=done,
        )

    # --------------------------------------------------------
    # INPUT INVENTORY
    # --------------------------------------------------------

    def capture_inputs(self) -> None:

        resources = step_resources(
            self.step,
            self.cfg,
            **self.context,
        )

        mode = self.options.fingerprint_mode

        if self.step == "diversity":

            self.record["samples_selected"] = (
                list(resources.samples)
            )

        if self.options.record_inputs:

            self.record["inputs"] = snapshot(
                [
                    *resources.required_inputs,
                    *resources.optional_inputs,
                ],
                mode,
            )

        if self.options.record_databases:

            self.record["databases"] = snapshot(
                resources.databases,
                mode,
            )

        if self.options.record_outputs:

            self.before_outputs = {
                str(p.absolute()): fingerprint(
                    p,
                    "fast",
                )
                for p in output_files(
                    self.output
                )
            }

    # --------------------------------------------------------
    # OUTPUT INVENTORY
    # --------------------------------------------------------

    def capture_outputs(self) -> None:

        if not self.options.record_outputs:
            return

        if not is_configured(
            self.step,
            self.cfg,
        ):
            return

        mode = self.options.fingerprint_mode

        rows = []

        for path in output_files(
            self.output
        ):

            current_fast = fingerprint(
                path,
                "fast",
            )

            previous = self.before_outputs.get(
                str(path.absolute())
            )

            row = (
                fingerprint(path, mode)
                if mode != "fast"
                else current_fast
            )

            row["observation"] = (
                "new"
                if previous is None
                else "unchanged_metadata"
                if previous == current_fast
                else "changed_metadata"
            )

            rows.append(row)

        self.record["outputs"] = rows

    # --------------------------------------------------------
    # COMMAND CAPTURE
    # --------------------------------------------------------

    @contextmanager
    def capture_commands(self):
        """Activate command recording for a scientific action."""

        active = (
            self.record
            if self.options.enabled
            and self.options.record_commands
            else None
        )

        token = _ACTIVE.set(active)

        try:

            yield

        finally:

            _ACTIVE.reset(token)

    # --------------------------------------------------------
    # CACHE DECISION
    # --------------------------------------------------------

    def on_decision(self, event):

        payload = event.payload

        self.record["cache"].update({
            "decision": payload.get("code"),

            "message": payload.get("message"),

            "hit": payload.get("hit", False),

            "blocking": payload.get(
                "blocking",
                False,
            ),

            "details": payload.get(
                "details",
                [],
            ),
        })

        self.record["transaction"]["state"] = (
            "decision"
        )

        self.persist()

    # --------------------------------------------------------
    # STARTED
    # --------------------------------------------------------

    def on_started(self, event):

        self.record["software_identity"] = (
            event.payload.get("software_identity")
        )

        self.record["transaction"]["state"] = (
            "running"
        )

        if is_configured(
            self.step,
            self.cfg,
        ):

            try:

                self.capture_inputs()

            except Exception as exc:

                self.record["warnings"].append(
                    "Pre-execution inventory incomplete: "
                    + type(exc).__name__
                )

        self.persist()

    # --------------------------------------------------------
    # ACTION COMPLETED
    # --------------------------------------------------------

    def on_action_completed(self, event):

        self.record["transaction"]["state"] = (
            "action_completed"
        )

        self.persist()

    # --------------------------------------------------------
    # VALIDATED
    # --------------------------------------------------------

    def on_validated(self, event):

        self.capture_outputs()

        self.record["cache"]["cache_key"] = (
            event.payload.get("cache_key")
        )

        self.record["transaction"]["state"] = (
            "validated"
        )

        self.record["pending_status"] = (
            event.payload.get(
                "status",
                "success",
            )
        )

        # Persist the validated attempt before publication
        # of either cache metadata or the done marker.
        self.record["status"] = "running"

        self.record["done_marker_present"] = False

        self.persist()

    # --------------------------------------------------------
    # COMMITTED
    # --------------------------------------------------------

    def on_committed(self, event):

        status = self.record.pop(
            "pending_status",
            "success",
        )

        self.record["transaction"]["state"] = (
            "committed"
        )

        self.finish(
            status,
            done=(self.output / ".done").is_file(),
        )

        self.persist()

        if status == "success":

            producer = (
                self.output / "provenance.json"
            )

            if producer.is_file():

                self.previous_producer = (
                    producer.read_bytes()
                )

            atomic_json(
                producer,
                self.record,
            )

            self.producer_replaced = True

    # --------------------------------------------------------
    # CACHE HIT
    # --------------------------------------------------------

    def on_skipped(self, event):

        self.record["transaction"]["state"] = (
            "skipped"
        )

        cached = load_cache(
            self.output
        )

        if cached is not None:

            self.record["cache"]["cache_key"] = (
                cached.get("cache_key")
            )

            self.record["cache"][
                "producer_attempt_id"
            ] = cached.get(
                "producer_attempt_id"
            )

            identity = cached.get(
                "identity",
                {},
            )

            self.record["software_identity"] = (
                identity.get("software")
            )

            if self.step == "diversity":

                self.record["samples_selected"] = (
                    identity.get("samples", [])
                )

        self.finish(
            "skipped_cached",
            done=(self.output / ".done").is_file(),
        )

        # Never replace the producing provenance record
        # when only reusing an existing result.
        self.persist()

    # --------------------------------------------------------
    # FAILED
    # --------------------------------------------------------

    def on_failed(self, event):

        self.record.pop(
            "pending_status",
            None,
        )

        self.record["transaction"]["state"] = (
            "failed"
        )

        self.record["error"] = {
            "type": event.payload.get(
                "error_type",
                "ExecutionBlockedError",
            ),

            "message": event.payload.get(
                "message",
                "Execution failed",
            ),
        }

        self.finish(
            "failed",
            done=(self.output / ".done").is_file(),
        )

        # Restore the previous producing record when a
        # transaction fails after replacing it.
        if self.producer_replaced:

            producer = (
                self.output / "provenance.json"
            )

            if self.previous_producer is None:

                producer.unlink(
                    missing_ok=True,
                )

            else:

                import json

                atomic_json(
                    producer,
                    json.loads(
                        self.previous_producer
                    ),
                )

            self.producer_replaced = False

        self.persist()

    # --------------------------------------------------------
    # EVENT DISPATCH
    # --------------------------------------------------------

    def __call__(
        self,
        event: ExecutionEvent,
    ) -> None:

        if not self.options.enabled:
            return

        if event.step != self.step:

            raise ValueError(
                "Execution step does not match observer"
            )

        if self.record is None:

            self.initialize(event)

        elif (
            self.record["attempt_id"]
            != event.attempt_id
        ):

            raise ValueError(
                "Observer cannot be reused "
                "for another execution attempt"
            )

        self.record["events"].append(
            event.to_dict()
        )

        handlers = {
            ExecutionEventType.DECISION:
                self.on_decision,

            ExecutionEventType.STARTED:
                self.on_started,

            ExecutionEventType.ACTION_COMPLETED:
                self.on_action_completed,

            ExecutionEventType.VALIDATED:
                self.on_validated,

            ExecutionEventType.COMMITTED:
                self.on_committed,

            ExecutionEventType.SKIPPED:
                self.on_skipped,

            ExecutionEventType.FAILED:
                self.on_failed,
        }

        handlers[event.event_type](event)
