"""Bind downstream completion to the Species inputs actually read."""
import functools
import hashlib
import inspect
import json
from contextlib import contextmanager
from contextvars import ContextVar

from .filesystem_visibility import refresh_directory
from .locking import execution_lock
from .provenance import atomic_json
from .runner import mark_done
from .species_access import species_table as guarded_table

STAMP = ".species-inputs.json"
_active = ContextVar("consumer_species_inputs", default=None)


def _identity(sample, table):
    state = sample / "species" / ".species_state.json"
    attempt = None
    if state.is_file():
        attempt = json.loads(state.read_bytes())["attempt"]
    digest = None
    if table is not None:
        with table.open("rb") as stream:
            h = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1048576), b""):
                h.update(chunk)
            digest = h.hexdigest()
    return {"attempt": attempt, "sha256": digest}


@contextmanager
def species_table(sample):
    """Record the version inside the same guarded read as the consumer."""
    with guarded_table(sample) as table:
        active = _active.get()
        if active is not None:
            observed = active["observed"]
            identity = _identity(sample, table)
            if observed.setdefault(sample, identity) != identity:
                raise RuntimeError("Species changed between reads")
        yield table


def _snapshot(samples, enabled):
    inputs = []
    for sample in samples:
        value = None
        if enabled:
            with guarded_table(sample) as table:
                value = _identity(sample, table)
        inputs.append({"sample": str(sample.absolute()), "species": value})
    return {"schema": 1, "enabled": enabled, "inputs": inputs}


def _matches(out, snapshot):
    stamp = out / STAMP
    marker = out / ".done"
    if (marker.is_symlink() or not marker.is_file()
            or stamp.is_symlink() or not stamp.is_file()):
        return False
    try:
        return json.loads(stamp.read_bytes()) == snapshot
    except (ValueError, FileNotFoundError):
        return False


def current_snapshot():
    active = _active.get()
    return active["snapshot"] if active is not None else None


def finish_consumer(out):
    """Reject changes during calculation before publishing completion."""
    active = _active.get()
    samples, enabled = active["samples"], active["enabled"]
    observed = active["observed"]
    expected = active["snapshot"]
    if enabled and any(observed.get(s) != row["species"]
                       for s, row in zip(samples, expected["inputs"])):
        raise RuntimeError("Species read differs from initial snapshot")
    if _snapshot(samples, enabled) != expected:
        raise RuntimeError("Species changed during downstream execution")
    atomic_json(out / STAMP, expected)
    mark_done(out)


def species_dependent(step):
    """Run outside @tracked so its cached decision sees the valid marker."""
    def decorate(fn):
        signature = inspect.signature(fn)

        @functools.wraps(fn)
        def wrapped(*args, **kwargs):
            bound = signature.bind(*args, **kwargs)
            bound.apply_defaults()
            params = bound.arguments
            cohort = step == "diversity"
            root = params["outdir"] if cohort else params["sampledir"]
            out = root / "cohort" / step if cohort else root / step
            with execution_lock(out):
                refresh_directory(out, missing_ok=False)
                if cohort:
                    names = params["samples"] or sorted(
                        p.parent.parent.name for p in root.glob("*/abundance/.done")
                    )
                    params["samples"] = list(names)
                    samples = [root / name for name in params["samples"]]
                    enabled = params["cfg"].diversity.exclude_unclassified
                else:
                    samples, enabled = [root], True
                marker = out / ".done"
                try:
                    snapshot = _snapshot(samples, enabled)
                    if params["force"] or not _matches(out, snapshot):
                        marker.unlink(missing_ok=True)
                    token = _active.set(dict(samples=samples, enabled=enabled,
                                             observed={}, snapshot=snapshot))
                    try:
                        return fn(*bound.args, **bound.kwargs)
                    finally:
                        _active.reset(token)
                except BaseException:
                    marker.unlink(missing_ok=True)
                    raise
        return wrapped
    return decorate
