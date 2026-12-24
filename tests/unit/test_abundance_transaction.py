"""abundance goes through the transactional cache (OBS-014): its config and inputs are tracked."""
import json
import random

import pytest
from simulate import rand_seq, simulate, write_fastq

from plantvirome.config import Config
from plantvirome.steps.abundance import run_abundance


@pytest.fixture
def case(tmp_path):
    rng = random.Random(5)
    g0, g1 = rand_seq(rng, 2700), rand_seq(rng, 2400)
    reads, _ = simulate([g0, g0, g1], n_reads=300, host_frac=0, chimera_frac=0.1, copies=(3, 8))
    s = tmp_path / "s1"
    (s / "hostdeplete").mkdir(parents=True)
    (s / "assemble").mkdir()
    write_fastq(s / "hostdeplete" / "reads.nonhost.fastq.gz", reads)
    (s / "assemble" / "contigs.fasta").write_text(f">c0\n{g0}\n>c1\n{g1}\n")
    cfg = Config(provenance={"enabled": True, "record_environment": False})
    return cfg, s, s / "abundance", (g0, g1)


def attempt(out):
    return json.loads((out / ".cache.json").read_text())["producer_attempt_id"]


def rel(out):
    rows = [l.split("\t") for l in (out / "abundance.tsv").read_text().splitlines()[1:]]
    return [float(r[7]) for r in rows]


def test_unchanged_run_is_served_from_the_cache(case):
    cfg, s, out, _ = case
    run_abundance(cfg, s, 2)
    first = attempt(out)
    run_abundance(cfg, s, 2)
    assert attempt(out) == first
    assert (out / ".done").is_file()                 # cohort discovery relies on this marker


def test_configuration_change_recomputes(case):
    cfg, s, out, _ = case
    run_abundance(cfg, s, 2)
    assert max(rel(out)) > 0
    cfg.abundance.min_breadth = 1.1                  # nothing can be detected any more
    run_abundance(cfg, s, 2)
    assert max(rel(out)) == 0


def test_input_change_recomputes(case):
    cfg, s, out, (g0, g1) = case
    run_abundance(cfg, s, 2)
    first = attempt(out)
    (s / "assemble" / "contigs.fasta").write_text(f">c0\n{g0}\n")
    run_abundance(cfg, s, 2)
    assert attempt(out) != first
    assert len((out / "abundance.tsv").read_text().splitlines()) == 2


def test_threads_do_not_invalidate(case):
    cfg, s, out, _ = case
    run_abundance(cfg, s, 1)
    first = attempt(out)
    run_abundance(cfg, s, 6)
    assert attempt(out) == first


def test_legacy_done_marker_is_recomputed_once(case):
    cfg, s, out, _ = case
    run_abundance(cfg, s, 2)
    (out / ".cache.json").unlink()                   # result written by a pre-migration version
    run_abundance(cfg, s, 2)
    first = attempt(out)
    run_abundance(cfg, s, 2)
    assert attempt(out) == first


def test_force_recomputes(case):
    cfg, s, out, _ = case
    run_abundance(cfg, s, 2)
    first = attempt(out)
    run_abundance(cfg, s, 2, force=True)
    assert attempt(out) != first
