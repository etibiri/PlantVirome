"""Detect deletion variants (defective molecules) of circular genomes from read split-alignments.

Reads are mapped to the reference genomes (minimap2 map-ont). A read that crosses a deletion aligns
in two pieces (or with one long CIGAR `D`) whose reference coordinates jump forward by `min_del` bp
or more, going round the circle: `end -> start` is the junction, `(start - end) mod length` the deleted
span. The usual wrap `length -> 0` of a full genome has span 0 and is ignored. A concatemer read counts
once per read (`reads`) however many laps it makes (`junctions`). Breakpoints within `tol` bp are one
variant. Circular references only (begomoviruses, satellites ...); needs no BAM tool.
"""
import re
from collections import defaultdict
from pathlib import Path

from ..logging import event
from ..runner import run
from .assemble import read_fasta

OPS = re.compile(r"(\d+)([MIDNSH=X])")
QGAP = 100      # max query gap/overlap between the two pieces of a split read
MIN_ALN = 100   # shortest alignment piece trusted


def find_junctions(sam, lengths: dict[str, int], min_del: int = 200, tol: int = 10,
                   min_reads: int = 5) -> list[dict]:
    """Variants sorted by read support. `sam` yields SAM lines; `lengths` maps reference -> bp."""
    pieces, hits, mapped = defaultdict(list), defaultdict(list), defaultdict(set)
    for line in sam:
        if line[0] == "@":
            continue
        f = line.split("\t")
        if int(f[1]) & 4 or f[2] not in lengths:
            continue
        ref, rs, ops = f[2], int(f[3]) - 1, [(int(n), o) for n, o in OPS.findall(f[5])]
        q = ops[0][0] if ops[0][1] in "SH" else 0
        pos, qe = rs, q
        for n, o in ops:
            if o in "MX=":
                pos, qe = pos + n, qe + n
            elif o == "I":
                qe += n
            elif o in "DN":
                if n >= min_del:
                    hits[ref].append((f[0], pos, pos + n))
                pos += n
        mapped[ref].add(f[0])
        if pos - rs >= MIN_ALN:
            pieces[f[0]].append((q, qe, ref, rs, pos))
    for read, v in pieces.items():
        v.sort()
        for (_, qe, ref, _, e), (q2, _, ref2, s, _) in zip(v, v[1:]):
            if ref == ref2 and abs(q2 - qe) <= QGAP:
                hits[ref].append((read, e, s))
    out = []
    for ref, rows in hits.items():
        n = lengths[ref]
        clusters = []   # [end, start, junction count, reads]
        for read, e, s in sorted(rows, key=lambda r: r[1:]):
            if min_del <= (s - e) % n <= n - min_del:
                for c in clusters:
                    if abs(c[0] - e) <= tol and abs(c[1] - s) <= tol:
                        c[2] += 1
                        c[3].add(read)
                        break
                else:
                    clusters.append([e, s, 1, {read}])
        for e, s, j, reads in clusters:
            if len(reads) >= min_reads:
                span = (s - e) % n
                out.append({"ref": ref, "ref_len": n, "end": e, "start": s, "deleted_bp": span,
                            "kept_bp": n - span, "reads": len(reads), "junctions": j,
                            "read_fraction": len(reads) / len(mapped[ref])})
    return sorted(out, key=lambda r: -r["reads"])


def run_deletions(reads: Path, refs: Path, outdir: Path, threads: int = 4, min_del: int = 200,
                  min_reads: int = 5, tol: int = 10) -> Path:
    """Standalone: map `reads` (FASTQ) to `refs` (FASTA); write deletions.tsv in `outdir`."""
    outdir.mkdir(parents=True, exist_ok=True)
    sam, tsv = outdir / "reads.sam", outdir / "deletions.tsv"
    run(["minimap2", "-ax", "map-ont", "-t", threads, "--secondary=no", refs, reads], stdout=sam)
    with open(sam) as fh:
        rows = find_junctions(fh, {k: len(v) for k, v in read_fasta(refs).items()}, min_del, tol, min_reads)
    sam.unlink()
    cols = ["ref", "ref_len", "end", "start", "deleted_bp", "kept_bp", "reads", "junctions", "read_fraction"]
    with open(tsv, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(f"{r[c]:.4f}" if c == "read_fraction" else str(r[c]) for c in cols) + "\n")
    event("deletions done", variants=len(rows), out=str(tsv))
    return tsv
