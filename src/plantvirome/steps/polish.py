"""Polish a contigs FASTA with Medaka, outside the assemble step.

Medaka is heavy (PyTorch), so it is an optional install: `pip install "plantvirome[medaka]"`, or put
`medaka_consensus` on the PATH from its own environment. The model must match the basecaller
(`medaka tools list_models`). Circular genomes (the default; begomoviruses, satellites ...) are padded
with their own ends and cut back at an anchor k-mer, as in `assemble`, so the junction is polished
too; `circular=False` runs Medaka on the sequences as they are. A sequence Medaka does not return, or
that fails the padding checks, stays unchanged.
"""
import shutil
from pathlib import Path

from ..logging import event
from ..runner import ToolError, run
from .assemble import medaka_polish, read_fasta

HINT = ("medaka_consensus not found on PATH: install the optional extra with "
        "`pip install 'plantvirome[medaka]'` (heavy: pulls PyTorch) or put Medaka from its own "
        "environment on the PATH (also needs bgzip and tabix)")


def run_polish(contigs: Path, reads: Path, model: str, outdir: Path, threads: int = 4,
               circular: bool = True) -> Path:
    """Write `polished.fasta` and `polish.tsv` (contig, length_in, length_out, changed) in `outdir`."""
    if not shutil.which("medaka_consensus"):
        raise ToolError(HINT)
    outdir.mkdir(parents=True, exist_ok=True)
    seqs = read_fasta(contigs)
    if circular:
        new = dict(zip(seqs, medaka_polish(list(seqs.values()), reads, model, threads, outdir)))
    else:
        mdir = outdir / "medaka"
        shutil.rmtree(mdir, ignore_errors=True)
        run(["medaka_consensus", "-i", reads, "-d", contigs, "-o", mdir, "-m", model, "-t", threads])
        got = read_fasta(mdir / "consensus.fasta")
        new = {k: got.get(k, v) for k, v in seqs.items()}
        shutil.rmtree(mdir)
    fa, tsv = outdir / "polished.fasta", outdir / "polish.tsv"
    with open(fa, "w") as f, open(tsv, "w") as t:
        t.write("contig\tlength_in\tlength_out\tchanged\n")
        for k, old in seqs.items():
            f.write(f">{k}\n{new[k]}\n")
            t.write(f"{k}\t{len(old)}\t{len(new[k])}\t{new[k] != old}\n")
    event("polish done", model=model, contigs=len(seqs), changed=sum(new[k] != v for k, v in seqs.items()),
          out=str(fa))
    return fa
