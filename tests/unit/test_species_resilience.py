"""Crash recovery at the Species transaction boundary. No external executables."""

import errno
import json
import multiprocessing as mp
import os
import signal
from unittest.mock import patch

import pytest

from plantvirome import execution, software_identity
from plantvirome.config import Config
from plantvirome.locking import LockTimeoutError
from plantvirome.provenance_observer import ProvenanceObserver
from plantvirome.steps import diversity, genbank, report, species


def _stub(*args):
    return {}


def _table(sp, sample, attempt, threads):
    (attempt / "species.tsv").write_text("contig\tcall\nrow\tfixture\n")


@pytest.fixture
def case(tmp_path, monkeypatch):
    cfg = Config()
    cfg.provenance.record_environment = False
    cfg.cache.fingerprint_mode = "sha256"
    cfg.species.reference = tmp_path / "resource"
    cfg.species.reference.write_text("fixture")
    (tmp_path / "assemble").mkdir()
    (tmp_path / "assemble/contigs.fasta").touch()
    monkeypatch.setattr(software_identity, "external_tool_identity", _stub)
    monkeypatch.setattr(species, "_write_species", _table)
    return cfg, tmp_path, tmp_path / "species"


def _kill(cfg, sample, point):
    obj, name = {
        "table": (execution, "compare_identity"),
        "cache": (execution, "publish_done"),
        "done": (ProvenanceObserver, "on_committed"),
        "history": (ProvenanceObserver, "persist"),
        "committed": (execution, "discard_quarantine"),
    }[point]
    original = getattr(obj, name)

    def stop(*args, **kwargs):
        if point == "history":
            original(*args, **kwargs)
            if args[0].record["transaction"]["state"] != "committed":
                return
        os.kill(os.getpid(), signal.SIGKILL)

    with patch.object(software_identity, "external_tool_identity", _stub), \
            patch.object(species, "_write_species", _table), patch.object(obj, name, stop):
        species.run_species(cfg, sample, 1, force=True)


def _join(child):
    child.join(15)
    if child.is_alive():
        child.kill()
        child.join()
        pytest.fail("worker timeout")


def _producer(out):
    return json.loads((out / ".cache.json").read_text())["producer_attempt_id"]


def _assert_hit(cfg, sample, out):
    producer = _producer(out)
    species.run_species(cfg, sample, 1)
    assert _producer(out) == producer
    assert diversity.identified_contigs(sample) == {"row"}


@pytest.mark.parametrize("point", ["table", "cache", "done", "history", "committed"])
def test_kill_and_recover(case, point):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    old = _producer(out)
    (out / "notes").write_text("private")
    child = mp.get_context("spawn").Process(target=_kill, args=(cfg, sample, point))
    child.start()
    _join(child)
    assert child.exitcode == -signal.SIGKILL
    assert (out / "species.tsv").is_file()
    assert (out / ".cache.json").exists() == (point != "table")
    assert (out / ".done").exists() == (point in {"done", "history", "committed"})
    before = _producer(out) if point != "table" else None
    archived = list((out / ".quarantine").rglob("species.tsv"))
    assert len(archived) == 1
    if point == "committed":
        assert diversity.identified_contigs(sample) == {"row"}
    else:
        with pytest.raises(RuntimeError, match="Species"):
            diversity.identified_contigs(sample)
        with pytest.raises(RuntimeError, match="Species"):
            genbank.run_genbank(cfg, sample, force=True)
        (sample / "genbank" / "contigs.qc.tsv").touch()
        with pytest.raises(RuntimeError, match="Species"):
            report.build(sample.parent)
    species.run_species(cfg, sample, 1)
    assert _producer(out) != old
    assert (_producer(out) == before) == (point == "committed")
    assert archived[0].is_file()
    assert (out / "notes").read_text() == "private"
    _assert_hit(cfg, sample, out)


@pytest.mark.parametrize("kind", [
    "bad_json", "key", "producer", "history", "marker", "output", "marker_link",
    "cache_link", "wrong_id", "output_digest",
])
def test_repair(case, kind):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    old = _producer(out)
    path = out / ".cache.json"
    if kind == "bad_json":
        path.write_text("{")
    elif kind in ("key", "wrong_id", "output_digest"):
        row = json.loads(path.read_text())
        field = dict(key="cache_key", wrong_id="producer_attempt_id",
                     output_digest="outputs_sha256")[kind]
        row[field] = "wrong"
        path.write_text(json.dumps(row))
    elif kind == "history":
        (out / ".provenance" / (old + ".json")).unlink()
    elif kind == "producer":
        (out / "provenance.json").write_text("{}")
    elif kind == "marker":
        (out / ".done").unlink()
    elif kind == "output":
        (out / "species.tsv").write_text("truncated")
    else:
        path = out / (".done" if kind == "marker_link" else ".cache.json")
        saved = sample / "foreign"
        path.rename(saved)
        original = saved.read_bytes()
        path.symlink_to(saved)
    species.run_species(cfg, sample, 1)
    assert _producer(out) != old
    if kind.endswith("_link"):
        assert saved.read_bytes() == original
        assert not path.is_symlink()
    _assert_hit(cfg, sample, out)


@pytest.mark.parametrize("target", ["species.tsv", ".cache.json", ".done", "provenance.json"])
def test_rename_failure(case, monkeypatch, target):
    cfg, sample, out = case
    original = os.replace

    def fail(src, dst, *args, **kwargs):
        if str(dst) == str(out / target):
            raise OSError(errno.EIO, "injected rename failure")
        return original(src, dst, *args, **kwargs)

    with monkeypatch.context() as m:
        m.setattr(os, "replace", fail)
        with pytest.raises(Exception, match="injected rename failure"):
            species.run_species(cfg, sample, 1)
    for name in (".cache.json", ".done", "species.tsv"):
        assert not (out / name).exists()
    species.run_species(cfg, sample, 1)
    _assert_hit(cfg, sample, out)


def _worker(cfg, sample, held=None, release=None):
    def write(*args):
        if held is not None:
            held.set()
            if not release.wait(15):
                raise TimeoutError("test release timeout")
        _table(*args)

    with patch.object(software_identity, "external_tool_identity", _stub), \
            patch.object(species, "_write_species", write):
        species.run_species(cfg, sample, 1)


def test_lock_contention(case):
    cfg, sample, out = case
    ctx = mp.get_context("spawn")
    held, release = ctx.Event(), ctx.Event()
    writer = ctx.Process(target=_worker, args=(cfg, sample, held, release))
    writer.start()
    try:
        assert held.wait(15)
        cfg.locking.timeout_seconds = 0
        with pytest.raises(LockTimeoutError):
            species.run_species(cfg, sample, 1)
        assert not (out / ".done").exists()
    finally:
        release.set()
        _join(writer)
    assert writer.exitcode == 0
    _assert_hit(cfg, sample, out)


@pytest.mark.parametrize("cache_enabled", [False, True])
@pytest.mark.parametrize("provenance", [False, True])
def test_modes(case, cache_enabled, provenance):
    cfg, sample, out = case
    cfg.cache.enabled = cache_enabled
    cfg.provenance.enabled = provenance
    species.run_species(cfg, sample, 1)
    assert diversity.identified_contigs(sample) == {"row"}
    assert (out / ".cache.json").exists() == cache_enabled
    cfg.species.reference = None
    species.run_species(cfg, sample, 1)
    assert not diversity.identified_contigs(sample)


@pytest.mark.parametrize("kind", ["missing", "pending", "bad_json", "wrong_attempt"])
def test_state_repair(case, kind):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    old = _producer(out)
    state = out / ".species_state.json"
    if kind == "missing":
        state.unlink()
    elif kind == "bad_json":
        state.write_text("{")
    else:
        row = json.loads(state.read_text())
        if kind == "pending":
            row["status"] = "pending"
        else:
            row["attempt"] = "other"
        state.write_text(json.dumps(row))
    with pytest.raises(RuntimeError, match="Species"):
        diversity.identified_contigs(sample)
    species.run_species(cfg, sample, 1)
    assert _producer(out) != old
    _assert_hit(cfg, sample, out)


def test_full_disk_on_commit(case, monkeypatch):
    cfg, sample, out = case
    original = execution.atomic_write_json

    def full(path, data):
        if data["status"] == "committed":
            raise OSError(errno.ENOSPC, "simulated disk full")
        original(path, data)

    with monkeypatch.context() as m:
        m.setattr(execution, "atomic_write_json", full)
        with pytest.raises(OSError, match="simulated disk full"):
            species.run_species(cfg, sample, 1)
    assert not (out / ".done").exists()
    assert not (out / ".cache.json").exists()
    assert not (out / "species.tsv").exists()
    species.run_species(cfg, sample, 1)
    _assert_hit(cfg, sample, out)


def test_legacy_table(tmp_path):
    out = tmp_path / "species"
    out.mkdir()
    _table(None, None, out, None)
    assert diversity.identified_contigs(tmp_path) == {"row"}
