"""Exercise the transaction boundary without invoking external tools."""

import json

import pytest

from plantvirome import execution, software_identity
from plantvirome.config import Config
from plantvirome.steps import species


@pytest.fixture
def case(tmp_path, monkeypatch):
    cfg = Config()
    cfg.cache.fingerprint_mode = "sha256"
    cfg.provenance.record_environment = False
    ref = tmp_path / "resource"
    ref.write_text("opaque resource")
    cfg.species.reference = ref
    inputs = tmp_path / "assemble"
    inputs.mkdir()
    (inputs / "contigs.fasta").write_text("")
    monkeypatch.setattr(software_identity, "external_tool_identity", lambda *a: {})
    monkeypatch.setattr(species, "read_refs", lambda path: {"stub": {}})
    monkeypatch.setattr(species, "read_fasta", lambda path: {})
    return cfg, tmp_path, tmp_path / "species"


@pytest.mark.parametrize("legacy_done", [False, True])
def test_unconfigured_removes_stale_output(case, legacy_done):
    cfg, sample, out = case
    cfg.species.reference = None
    out.mkdir()
    if legacy_done:
        (out / ".done").touch()
    for name in ("species.tsv", "contigs_vs_refs.paf", "notes.txt"):
        (out / name).write_text("old")
    species.run_species(cfg, sample, 1)
    assert not (out / "species.tsv").exists()
    assert not (out / "contigs_vs_refs.paf").exists()
    assert (out / "notes.txt").read_text() == "old"
    assert (out / ".done").exists()


def test_hit_preserves_producer(case):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    producer = (out / "provenance.json").read_bytes()
    species.run_species(cfg, sample, 1)
    assert (out / "provenance.json").read_bytes() == producer
    rows = [json.loads(p.read_text()) for p in (out / ".provenance").glob("*.json")]
    assert len(rows) == 2
    (hit,) = [row for row in rows if row["status"] == "skipped_cached"]
    assert hit["cache"]["producer_attempt_id"] == json.loads(producer)["attempt_id"]


@pytest.mark.parametrize("change", ["input", "resource", "output", "force", "threads", "unrelated"])
def test_cache_contract(case, change):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    cache = out / ".cache.json"
    original = json.loads(cache.read_text())["producer_attempt_id"]
    if change == "input":
        (sample / "assemble/contigs.fasta").write_text(" ")
    if change == "resource":
        cfg.species.reference.write_text("updated")
    if change == "output":
        (out / "species.tsv").write_text("damaged")
    if change == "unrelated":
        cfg.locking.timeout_seconds = 12
    species.run_species(cfg, sample, 2 if change == "threads" else 1, force=change == "force")
    current = json.loads(cache.read_text())["producer_attempt_id"]
    # species results do not depend on threads (OBS-011): like an unrelated change, a cache hit
    assert (current == original) == (change in ("unrelated", "threads"))
    assert (out / "species.tsv").read_text() == species.HEADER


def test_disable_after_success(case):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)
    cfg.species.reference = None
    species.run_species(cfg, sample, 1)
    assert not (out / "species.tsv").exists()


def test_commit_failure(case, monkeypatch):
    cfg, sample, out = case

    def fail(*args, **kwargs):
        raise OSError("simulated commit failure")

    with monkeypatch.context() as patch:
        patch.setattr(execution, "publish_done", fail)
        with pytest.raises(OSError, match="simulated commit failure"):
            species.run_species(cfg, sample, 1)
    for name in (".done", ".cache.json", "species.tsv"):
        assert not (out / name).exists()
    species.run_species(cfg, sample, 1)
    assert (out / ".done").exists()


@pytest.mark.parametrize("verify", [True, False])
def test_stale_table_after_disabled_cache_hit(case, verify):
    cfg, sample, out = case
    cfg.cache.verify_outputs = verify
    cfg.species.reference = None
    species.run_species(cfg, sample, 1)
    table = out / "species.tsv"
    table.write_text("restored stale data")
    species.run_species(cfg, sample, 1)
    assert not table.exists()


def test_failure_while_writing(case, monkeypatch):
    cfg, sample, out = case
    species.run_species(cfg, sample, 1)

    def interrupted(sp, sampledir, attempt, threads):
        (attempt / "species.tsv").write_text("partial")
        assert not (out / "species.tsv").exists()
        raise KeyboardInterrupt()

    monkeypatch.setattr(species, "_write_species", interrupted)
    with pytest.raises(KeyboardInterrupt):
        species.run_species(cfg, sample, 1, force=True)
    for name in (".done", ".cache.json", "species.tsv"):
        assert not (out / name).exists()
    assert not list(out.glob(".species-*"))


def test_reference_changes_during_action(case, monkeypatch):
    cfg, sample, out = case
    write = species._write_species

    def changing(*args):
        write(*args)
        cfg.species.reference.write_text("updated during action")

    monkeypatch.setattr(species, "_write_species", changing)
    with pytest.raises(execution.InputChangedError):
        species.run_species(cfg, sample, 1)
    for name in (".done", ".cache.json", "species.tsv"):
        assert not (out / name).exists()
