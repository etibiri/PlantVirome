import pytest

from plantvirome.runner import ToolError
from plantvirome.steps import polish


def fasta(tmp_path):
    f = tmp_path / "c.fa"
    f.write_text(">a\nAAAACCCC\n>b\nGGGGTTTT\n")
    return f


def test_missing_medaka_names_the_extra(tmp_path, monkeypatch):
    monkeypatch.setattr(polish.shutil, "which", lambda _: None)
    with pytest.raises(ToolError, match=r"plantvirome\[medaka\]"):
        polish.run_polish(fasta(tmp_path), tmp_path / "r.fq", "m", tmp_path / "o")


def test_circular_keeps_names_and_flags_changes(tmp_path, monkeypatch):
    monkeypatch.setattr(polish.shutil, "which", lambda _: "/x/medaka_consensus")
    monkeypatch.setattr(polish, "medaka_polish", lambda seqs, *_: [seqs[0].replace("A", "T", 1), seqs[1]])
    out = polish.run_polish(fasta(tmp_path), tmp_path / "r.fq", "m", tmp_path / "o")
    assert out.read_text() == ">a\nTAAACCCC\n>b\nGGGGTTTT\n"
    assert (tmp_path / "o" / "polish.tsv").read_text().splitlines()[1:] == ["a\t8\t8\tTrue", "b\t8\t8\tFalse"]


def test_linear_runs_medaka_once_and_keeps_missing_contig(tmp_path, monkeypatch):
    monkeypatch.setattr(polish.shutil, "which", lambda _: "/x/medaka_consensus")
    calls = []

    def fake_run(cmd, **_):
        calls.append(cmd)
        mdir = cmd[cmd.index("-o") + 1]
        mdir.mkdir()
        (mdir / "consensus.fasta").write_text(">a\nAAAACCCG\n")   # b not returned

    monkeypatch.setattr(polish, "run", fake_run)
    out = polish.run_polish(fasta(tmp_path), tmp_path / "r.fq", "m", tmp_path / "o", circular=False)
    assert len(calls) == 1 and out.read_text() == ">a\nAAAACCCG\n>b\nGGGGTTTT\n"
    assert not (tmp_path / "o" / "medaka").exists()
