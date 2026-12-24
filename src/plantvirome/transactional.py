"""Transactional instrumentation of PlantVirome scientific functions.

This decorator connects scientific step entry points to the smart
cache, execution lifecycle and provenance observer.

Scientific functions must not manage their own completion markers.
"""

import functools
import inspect

from pathlib import Path

from typing import Any

from .dependencies import validate_step
from .execution import execute_step
from .logging import event
from .cache import SoftwareProvider
from .provenance_observer import ProvenanceObserver


def transactional(
    step: str,
    *,
    software_provider: SoftwareProvider | None = None,
):
    """Execute a scientific step through the transaction layer."""

    validate_step(step)

    def decorate(fn):

        signature = inspect.signature(fn)

        @functools.wraps(fn)
        def wrapped(*args, **kwargs):

            # Resolve positional and keyword arguments using
            # the original scientific function signature.
            bound = signature.bind(*args, **kwargs)
            bound.apply_defaults()

            arguments = bound.arguments

            cfg = arguments["cfg"]

            context = {
                "sampledir": arguments.get("sampledir"),
                "outdir": arguments.get("outdir"),
                "reads": arguments.get("reads"),
                "samples": arguments.get("samples"),
                "threads": arguments.get("threads"),
                "force": arguments.get("force", False),
            }

            # Provenance observes execution but never makes
            # an independent cache decision.
            observer = ProvenanceObserver(
                step,
                cfg,
                **context,
            )

            action_result: Any = None

            def action():

                nonlocal action_result

                with observer.capture_commands():

                    action_result = fn(
                        *bound.args,
                        **bound.kwargs,
                    )

            result = execute_step(
                step,
                cfg,
                action,
                observer=observer,
                software_provider=software_provider,
                require_provenance=cfg.provenance.enabled,
                **context,
            )

            if not result.executed:
                # Cached or unconfigured: say so, the step body never ran.
                sampledir = context["sampledir"]
                state = "done" if result.status == "skipped_cached" else result.status.removeprefix("skipped_")
                event(f"{step} skipped ({state})", **({"sample": Path(sampledir).name} if sampledir else {}))

            # Existing scientific steps return None.
            # Preserve the underlying function's return value
            # when an actual computation has taken place.
            if result.executed:
                return action_result

            return None

        return wrapped

    return decorate
