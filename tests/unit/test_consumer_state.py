"""Inert file-level tests, with no external programs or sequence data."""
import json
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from plantvirome.config import Config
from plantvirome.consumer_state import (
    STAMP, finish_consumer, species_dependent, species_table,
)
from plantvirome.provenance import tracked
from plantvirome.runner import step_done


class TestConsumerState(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.sample = self.root / "s"
        self.out = self.sample / "genbank"
        self.table = self.sample / "species/species.tsv"
        self.table.parent.mkdir(parents=True)
        self.table.write_text("P1")
        self.cfg = Config(provenance={"enabled": True, "record_environment": False})
        self.calls = []
        self.after = lambda: None

        @species_dependent("genbank")
        @tracked("genbank")
        def consume(cfg, sampledir, force=False):
            if step_done(self.out) and not force:
                return
            with species_table(sampledir) as table:
                self.calls.append(table.read_text() if table else None)
            self.after()
            finish_consumer(self.out)

        self.consume = lambda force=False: consume(self.cfg, self.sample, force)

    def test_refresh_and_skip(self):
        self.consume()
        self.consume()
        self.table.write_text("P2")
        self.consume()
        self.assertEqual(self.calls, ["P1", "P2"])
        history = [json.loads(p.read_bytes()) for p in (self.out / ".provenance").glob("*.json")]
        self.assertCountEqual([x["status"] for x in history], ["success", "skipped_cached", "success"])
        latest = json.loads((self.out / "provenance.json").read_bytes())
        self.assertEqual(latest["species_inputs"], json.loads((self.out / STAMP).read_bytes()))
        self.assertNotIn(STAMP, str(latest["outputs"]))

    def test_legacy_marker_and_invalid_stamp(self):
        self.out.mkdir()
        (self.out / ".done").touch()
        self.consume()
        (self.out / STAMP).write_text("{")
        self.consume()
        self.consume(force=True)
        self.assertEqual(len(self.calls), 3)

    def test_disappearance_and_return(self):
        self.consume()
        self.table.unlink()
        self.consume()
        self.consume()
        self.table.write_text("P2")
        self.consume()
        self.assertEqual(self.calls, ["P1", None, "P2"])

    def test_interrupted_upstream(self):
        self.consume()
        (self.table.parent / ".species_state.json").write_text('{"status":"pending"}')
        with self.assertRaisesRegex(RuntimeError, "incomplete"):
            self.consume()
        self.assertFalse(step_done(self.out))

    def test_mid_run_change(self):
        self.after = lambda: self.table.write_text("P2")
        with self.assertRaisesRegex(RuntimeError, "changed during"):
            self.consume()
        self.assertFalse(step_done(self.out))

    def test_upstream_files_and_own_config(self):
        """Any upstream file the consumer reads, and its own config, make it stale (not only Species)."""
        ab = self.sample / "abundance/abundance.tsv"
        ab.parent.mkdir()
        ab.write_text("D1")
        self.consume()
        self.consume()                                 # unchanged inputs: served from the cache
        self.assertEqual(len(self.calls), 1)
        ab.write_text("D2")                            # abundance republished
        self.consume()
        self.assertEqual(len(self.calls), 2)
        self.consume()
        self.assertEqual(len(self.calls), 2)
        sat = self.sample / "satellite/satellites.tsv"  # a file that did not exist appears
        sat.parent.mkdir()
        sat.write_text("S1")
        self.consume()
        self.assertEqual(len(self.calls), 3)
        self.cfg.genbank.min_depth = self.cfg.genbank.min_depth + 1   # its own configuration
        self.consume()
        self.assertEqual(len(self.calls), 4)
        (self.root / "cohort/diversity").mkdir(parents=True)          # contamination written by diversity
        (self.root / "cohort/diversity/contamination.tsv").write_text("C1")
        self.consume()
        self.assertEqual(len(self.calls), 5)

    def test_upstream_file_changed_during_run(self):
        ab = self.sample / "abundance/abundance.tsv"
        ab.parent.mkdir()
        ab.write_text("D1")
        self.after = lambda: ab.write_text("D2")
        with self.assertRaisesRegex(RuntimeError, "changed during"):
            self.consume()
        self.assertFalse(step_done(self.out))

    def test_concurrent_calls(self):
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(lambda _: self.consume(), range(2)))
        self.assertEqual(self.calls, ["P1"])

    def test_cohort_selection(self):
        out = self.root / "cohort/diversity"

        @species_dependent("diversity")
        def consume(cfg, outdir, samples=None, force=False):
            if step_done(out) and not force:
                return
            self.calls.append(samples)
            if cfg.diversity.exclude_unclassified:
                for name in samples:
                    with species_table(outdir / name):
                        pass
            finish_consumer(out)

        self.cfg.diversity.exclude_unclassified = False
        consume(self.cfg, self.root, ["s"])
        self.table.write_text("P2")
        consume(self.cfg, self.root, ["s"])
        self.cfg.diversity.exclude_unclassified = True
        consume(self.cfg, self.root, ["s"])
        for name in ("s", "t"):
            path = self.root / name / "abundance"
            path.mkdir(parents=True)
            (path / ".done").touch()
        consume(self.cfg, self.root)
        self.assertEqual(self.calls, [["s"], ["s"], ["s", "t"]])
