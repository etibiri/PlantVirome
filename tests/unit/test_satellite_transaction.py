"""satellite goes through the transactional cache (OBS-014): groups, inputs and references are tracked."""
import json
import random
import shutil

import pytest
from simulate import rand_seq

from plantvirome.config import Config
from plantvirome.steps.satellite import run_satellite
from test_satellite import diverge, make_sample

pytestmark = pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 not on PATH")


@pytest.fixture
def case(tmp_path):
    rng = random.Random(1)
    b1 = rand_seq(rng, 1350)
    (tmp_path / "beta.fa").write_text(f">B1.1|Beta_one|1|satellite\n{b1}\n")
    contigs = {"s1_c1": diverge(rng, b1, 0.03), "s1_c2": diverge(rng, b1, 0.12)}
    d = make_sample(tmp_path, contigs, "")

    def config(threshold=0.91, extra=None):
        groups = {"betasatellite": {"reference": str(tmp_path / "beta.fa"), "species_threshold": threshold}}
        groups.update(extra or {})
        return Config.model_validate({"satellite": {"groups": groups},
                                      "provenance": {"enabled": True, "record_environment": False}})
    return config, d, d / "satellite", tmp_path, b1


def attempt(out):
    return json.loads((out / ".cache.json").read_text())["producer_attempt_id"]


def calls(out):
    rows = (out / "satellites.tsv").read_text().splitlines()[1:]
    return {r.split("\t")[0]: r.split("\t")[8] for r in rows}


def test_unchanged_run_is_served_from_the_cache(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 2)
    first = attempt(out)
    run_satellite(config(), d, 2)
    assert attempt(out) == first and (out / ".done").is_file()


def test_threshold_change_recomputes(case):
    config, d, out, _, _ = case
    run_satellite(config(0.91), d, 2)
    assert calls(out)["s1_c1"] == "known_satellite"
    run_satellite(config(0.999), d, 2)                # used to answer "skipped (done)"
    assert calls(out)["s1_c1"] == "novel_satellite_candidate"


def test_adding_a_group_recomputes(case):
    config, d, out, tmp, b1 = case
    run_satellite(config(), d, 2)
    first = attempt(out)
    (tmp / "alpha.fa").write_text(f">A1.1|Alpha_one|3|satellite\n{rand_seq(random.Random(8), 1380)}\n")
    run_satellite(config(extra={"alphasatellite": {"reference": str(tmp / "alpha.fa")}}), d, 2)
    assert attempt(out) != first


def test_reference_content_change_recomputes(case):
    config, d, out, tmp, _ = case
    run_satellite(config(), d, 2)
    first = attempt(out)
    (tmp / "beta.fa").write_text(f">B9.1|Beta_nine|9|satellite\n{rand_seq(random.Random(9), 1350)}\n")
    run_satellite(config(), d, 2)
    assert attempt(out) != first
    assert calls(out) == {}


def test_contigs_change_recomputes(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 2)
    first = attempt(out)
    (d / "assemble" / "contigs.fasta").write_text(f">s1_c9\n{rand_seq(random.Random(3), 1300)}\n")
    run_satellite(config(), d, 2)
    assert attempt(out) != first


def test_threads_do_not_invalidate(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 1)
    first = attempt(out)
    run_satellite(config(), d, 6)
    assert attempt(out) == first


def test_legacy_done_marker_is_recomputed_once(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 2)
    (out / ".cache.json").unlink()
    run_satellite(config(), d, 2)
    first = attempt(out)
    run_satellite(config(), d, 2)
    assert attempt(out) == first


def test_groups_added_after_an_unconfigured_run_are_used(case):
    config, d, out, _, _ = case
    run_satellite(Config(provenance={"enabled": True, "record_environment": False}), d, 2)
    assert (out / ".done").is_file() and not (out / "satellites.tsv").exists()
    run_satellite(config(), d, 2)                     # OBS-014 as met on the real data
    assert calls(out)["s1_c1"] == "known_satellite"


def test_no_temporary_file_is_left_in_the_output(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 2)
    assert sorted(p.name for p in out.iterdir() if not p.name.startswith(".")) == [
        "provenance.json", "satellites.tsv"]


def test_force_recomputes(case):
    config, d, out, _, _ = case
    run_satellite(config(), d, 2)
    first = attempt(out)
    run_satellite(config(), d, 2, force=True)
    assert attempt(out) != first
