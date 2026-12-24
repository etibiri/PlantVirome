"""Bind downstream completion to the inputs the consumer actually read: the Species table
and the upstream result files, plus its own configuration section."""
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
# Upstream files each consumer reads, relative to a sample directory. The consumer is stale as
# soon as one of them changes, whichever step produced it (migrated or not).
INPUT_FILES = {
    "diversity": ("assemble/contigs.fasta", "abundance/abundance.tsv",
                  "classify/taxonomy.tsv", "satellite/satellites.tsv"),
    "genbank": ("assemble/contigs.fasta", "assemble/contigs.tsv", "classify/taxonomy.tsv",
                "abundance/abundance.tsv", "satellite/satellites.tsv",
                "../cohort/diversity/contamination.tsv"),
}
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


def _file_digest(path):
    if path is None or not path.is_file():
        return None
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def _config_identity(cfg, step):
    """Digest of the consumer's own configuration section and the files it names."""
    if cfg is None:
        return None
    section = getattr(cfg, step)
    dump = json.dumps(section.model_dump(mode="json"), sort_keys=True, default=str)
    files = {}
    if step == "genbank":
        files["metadata_csv"] = _file_digest(section.metadata_csv)
    return {"section": hashlib.sha256(dump.encode()).hexdigest(), "files": files}


def _snapshot(samples, enabled, step=None, cfg=None):
    inputs = []
    for sample in samples:
        value = None
        if enabled:
            with guarded_table(sample) as table:
                value = _identity(sample, table)
        row = {"sample": str(sample.absolute()), "species": value}
        if step in INPUT_FILES:
            row["files"] = {rel: _file_digest(sample / rel) for rel in INPUT_FILES[step]}
        inputs.append(row)
    snapshot = {"schema": 2, "enabled": enabled, "inputs": inputs}
    if step in INPUT_FILES:
        snapshot["config"] = _config_identity(cfg, step)
    return snapshot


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
    if _snapshot(samples, enabled, active["step"], active["cfg"]) != expected:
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
                    snapshot = _snapshot(samples, enabled, step, params["cfg"])
                    if params["force"] or not _matches(out, snapshot):
                        marker.unlink(missing_ok=True)
                    token = _active.set(dict(samples=samples, enabled=enabled, step=step,
                                             cfg=params["cfg"], observed={}, snapshot=snapshot))
                    try:
                        return fn(*bound.args, **bound.kwargs)
                    finally:
                        _active.reset(token)
                except BaseException:
                    marker.unlink(missing_ok=True)
                    raise
        return wrapped
    return decorate
