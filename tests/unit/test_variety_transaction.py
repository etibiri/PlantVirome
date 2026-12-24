"""variety goes through the transactional cache (OBS-014): config, reads and references are tracked."""
import json
import random
import shutil

import pytest
from simulate import mutate, rand_seq, write_fastq

from plantvirome.config import Config
from plantvirome.steps.variety import run_variety

pytestmark = pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 not on PATH")


@pytest.fixture
def case(tmp_path):
    rng = random.Random(0)
    ref = rand_seq(rng, 5000)
    sample = list(ref)
    for p in (500, 1200, 2000, 3000):
        sample[p] = next(b for b in "ACGT" if b != ref[p])
    sample = "".join(sample)
    reads = []
    for i in range(160):
        s = rng.randrange(0, 2500)
        reads.append((f"r{i}", mutate(rng, sample[s:s + 1500], 0.03)))
    (tmp_path / "ref.fa").write_text(f">chloro\n{ref}\n")
    (tmp_path / "s1" / "qc").mkdir(parents=True)
    write_fastq(tmp_path / "s1" / "qc" / "reads.qc.fastq.gz", reads)
    cfg = Config.model_validate({"host": {"variety_references": [str(tmp_path / "ref.fa")]},
                                 "provenance": {"enabled": True, "record_environment": False}})
    return cfg, tmp_path / "s1", tmp_path / "s1" / "variety", tmp_path, reads


def attempt(out):
    return json.loads((out / ".cache.json").read_text())["producer_attempt_id"]


def n_variants(out):
    return len((out / "variants.tsv").read_text().splitlines()) - 1


def test_unchanged_run_is_served_from_the_cache(case):
    cfg, s, out, _, _ = case
    run_variety(cfg, s, 2)
    first = attempt(out)
    run_variety(cfg, s, 2)
    assert attempt(out) == first and (out / ".done").is_file()


def test_configuration_change_recomputes(case):
    cfg, s, out, _, _ = case
    run_variety(cfg, s, 2)
    assert n_variants(out) == 4
    cfg.variety.min_depth = 1000                     # no position is covered deeply enough
    run_variety(cfg, s, 2)
    assert n_variants(out) == 0


def test_reads_change_recomputes(case):
    cfg, s, out, _, reads = case
    run_variety(cfg, s, 2)
    first = attempt(out)
    write_fastq(s / "qc" / "reads.qc.fastq.gz", reads[:100])
    run_variety(cfg, s, 2)
    assert attempt(out) != first


def test_reference_change_recomputes(case):
    cfg, s, out, tmp, _ = case
    run_variety(cfg, s, 2)
    first = attempt(out)
    (tmp / "ref.fa").write_text(">chloro\n" + rand_seq(random.Random(9), 5000) + "\n")
    run_variety(cfg, s, 2)
    assert attempt(out) != first


def test_threads_do_not_invalidate(case):
    cfg, s, out, _, _ = case
    run_variety(cfg, s, 1)
    first = attempt(out)
    run_variety(cfg, s, 6)
    assert attempt(out) == first


def test_legacy_done_marker_is_recomputed_once(case):
    cfg, s, out, _, _ = case
    run_variety(cfg, s, 2)
    (out / ".cache.json").unlink()
    run_variety(cfg, s, 2)
    first = attempt(out)
    run_variety(cfg, s, 2)
    assert attempt(out) == first


def test_adding_references_after_an_unconfigured_run_recomputes(case):
    cfg, s, out, tmp, _ = case
    bare = Config(provenance={"enabled": True, "record_environment": False})
    run_variety(bare, s, 2)
    assert (out / ".done").is_file() and not (out / "variants.tsv").exists()
    run_variety(cfg, s, 2)                           # used to answer "skipped (done)" silently
    assert n_variants(out) == 4


def test_force_recomputes(case):
    cfg, s, out, _, _ = case
    run_variety(cfg, s, 2)
    first = attempt(out)
    run_variety(cfg, s, 2, force=True)
    assert attempt(out) != first
