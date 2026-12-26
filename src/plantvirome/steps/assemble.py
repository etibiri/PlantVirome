"""Step 4: assemble RCA reads into circular genome contigs (units method, or Flye).

Every unit is one genome copy of a circular template, in random rotation and
strand. Generic long-read assemblers (Flye was tried) behaved erratically on such
fixed-length, fully overlapping reads, so units are assembled directly:
  1. take a seed unit and map all remaining units to seed+seed (absorbs rotation),
  2. units aligning end to end (>= min_identity, >= min_cover) join the cluster,
  3. a per-position majority vote (substitutions, deletions, insertions) over the
     members gives the contig, in the seed's coordinates,
  4. repeat on the units that did not join.
Limits: closely related strains (above min_identity) collapse into one majority
consensus; divergent ones (below it) become separate contigs; a template
that is not a full circle (no concatemer) cannot be assembled here.

Alternative (assemble.method: flye): de novo assembly of the raw reads with Flye --meta.
Raw concatemers make Flye assemble tandem multimers (a 2.7 kb genome comes out as a
13.5 kb "circular" contig), so contigs are collapsed back to one genome copy with
TideHunter. Flye is slow on deep, redundant RCA data (minutes for a few Mb), hence the
read subsampling; reads below the cap are all used. Unlike the units method it can
use reads without a clean concatemer, but it does not correct chimeras: they were
already removed only from the units, not from the raw reads.

Polishing (after either method): `polish_rounds` rounds of Racon with the host-depleted
reads (minimap2 map-ont, one primary alignment per read, so a concatemer counts once per
round), then, if `polish_medaka_model` is set, one Medaka round (neural, basecaller-specific
model). Circular contigs are padded with their own other end before each tool and cut back
at an anchor k-mer afterwards (Racon trims target ends; `--no-trimming` inserts bases at
window edges), so the circular junction is polished too. The origin shifts by about 10 bp
per round (`genbank` reorients). Contigs under 300 bp or without read support stay as they
were; a polish that changes a contig's length by more than 5 % is rejected. Pre-polish
sequences are kept in contigs.prepolish.fasta.
"""
import gzip
import random
import re
import shutil
from collections import defaultdict
from pathlib import Path

from ..config import Assemble, Config
from ..logging import event
from ..software_identity import build_software_identity
from ..transactional import transactional
from ..runner import ToolError, run
from .rca import parse_tidehunter

CS = re.compile(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif line:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def consensus(seed: str, alns: list[tuple[int, int, str]]) -> str:
    """Majority-vote polish of `seed` from (ref_start, ref_end, cs) alignments to seed+seed."""
    n = len(seed)
    depth = [0] * n
    subs = [defaultdict(int) for _ in range(n)]
    dels = [0] * n
    ins = [defaultdict(int) for _ in range(n)]
    for rs, re_, cs in alns:
        for p in range(rs, re_):
            depth[p % n] += 1
        pos = rs
        for m in CS.finditer(cs):
            if m.group(1):
                pos += int(m.group(1))
            elif m.group(2):
                subs[pos % n][m.group(3).upper()] += 1
                pos += 1
            elif m.group(4):
                ins[(pos - 1) % n][m.group(4).upper()] += 1   # inserted after previous base
            else:
                for j in range(len(m.group(5))):
                    dels[(pos + j) % n] += 1
                pos += len(m.group(5))
    out = []
    for p in range(n):
        d = depth[p]
        if d and dels[p] > d / 2:
            pass
        else:
            counts = dict(subs[p])
            counts[seed[p]] = counts.get(seed[p], 0) + d - sum(subs[p].values()) - dels[p]
            out.append(max(counts, key=counts.get))
        if ins[p]:
            best, k = max(ins[p].items(), key=lambda kv: kv[1])
            if k > d / 2:
                out.append(best)
    return "".join(out)


def best_alignments(paf: Path, a: Assemble) -> dict[str, tuple[int, int, str]]:
    """Per unit, its longest alignment if it passes identity and coverage."""
    best: dict[str, tuple[int, tuple[int, int, str]]] = {}
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            span = int(f[3]) - int(f[2])
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
            if cs and int(f[10]) and int(f[9]) / int(f[10]) >= a.min_identity \
                    and span / int(f[1]) >= a.min_cover and span > best.get(f[0], (0,))[0]:
                best[f[0]] = (span, (int(f[7]), int(f[8]), cs))
    return {k: v[1] for k, v in best.items()}


def cluster_units(units: dict[str, str], a: Assemble, threads: int, work: Path) -> list[tuple[str, int]]:
    """Returns [(consensus, n_units)] sorted by decreasing n_units."""
    remaining = dict(units)
    contigs = []
    ref, qry, paf = work / "seed.fa", work / "units.fa", work / "seed.paf"
    while len(remaining) >= a.min_cluster_units:
        name, seed = next(iter(remaining.items()))
        ref.write_text(f">seed\n{seed}{seed}\n")
        qry.write_text("".join(f">{k}\n{v}\n" for k, v in remaining.items()))
        run(["minimap2", "-c", "--cs", "-x", "map-ont", "-t", threads, "--secondary=no", ref, qry],
            stdout=paf)
        members = best_alignments(paf, a)
        if len(members) >= a.min_cluster_units:
            contigs.append((consensus(seed, list(members.values())), len(members)))
            for k in members:
                remaining.pop(k, None)
        remaining.pop(name, None)  # the seed leaves in any case, so the loop ends
    for f in (ref, qry, paf):
        f.unlink(missing_ok=True)
    return sorted(contigs, key=lambda c: -c[1])


def subsample_fastq(src: Path, dest: Path, max_bases: int | None, seed: int) -> tuple[int, int]:
    """Copy reads from src to dest keeping a random fraction so that about max_bases remain.
    Returns (bases_in, bases_out)."""
    def records(fh):
        while header := fh.readline():
            yield header, fh.readline(), fh.readline(), fh.readline()

    with gzip.open(src, "rt") as fh:
        total = sum(len(seq) - 1 for _, seq, _, _ in records(fh))
    keep = 1.0 if not max_bases or total <= max_bases else max_bases / total
    rng, kept = random.Random(seed), 0
    with gzip.open(src, "rt") as fh, gzip.open(dest, "wt") as out:
        for header, seq, plus, qual in records(fh):
            if keep >= 1.0 or rng.random() < keep:
                out.write(header + seq + plus + qual)
                kept += len(seq) - 1
    return total, kept


def collapse_multimers(contigs: dict[str, str], cfg: Config, threads: int,
                       work: Path) -> dict[str, tuple[str, float, bool]]:
    """Replace contigs made of >= min_copies tandem copies by their consensus unit.
    Returns name -> (sequence, copies, multi); copies is 0 for contigs left unchanged, and `multi`
    marks those with several tandem regions (a mosaic of concatemers: no single consensus unit)."""
    fa, tab = work / "flye_contigs.fa", work / "flye_contigs.tsv"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in contigs.items()))
    r = cfg.rca
    run(["TideHunter", "-f", 2, "-t", threads, "-c", r.min_copies, "-p", r.min_period,
         "-P", r.max_period, fa], stdout=tab)
    regions = parse_tidehunter(tab)
    fa.unlink()
    tab.unlink()
    out = {}
    for name, seq in contigs.items():
        regs = regions.get(name, [])
        if len(regs) == 1 and (regs[0]["end"] - regs[0]["start"]) / len(seq) >= r.min_read_cover:
            out[name] = (regs[0]["seq"], regs[0]["copies"], False)
        else:
            out[name] = (seq, 0.0, len(regs) > 1)
    return out


def viral_reads(cfg: Config, sampledir: Path, out: Path, threads: int) -> Path:
    """Write the QC'd reads that have a DIAMOND blastx hit in databases.viral_protein."""
    try:
        db = cfg.databases["viral_protein"]
    except KeyError:
        raise ToolError("config databases.viral_protein is required for flye_reads: viral") from None
    src = sampledir / "qc" / "reads.qc.fastq.gz"
    hits = out / "viral_reads.tsv"
    run(["diamond", "blastx", f"--{cfg.classify.sensitivity}", "-d", db, "-q", src, "-o", hits,
         "--outfmt", "6", "qseqid", "-e", cfg.assemble.flye_viral_evalue, "-p", threads,
         "--frameshift", 15, "--max-target-seqs", 1])
    ids = {line.strip() for line in open(hits)}
    hits.unlink()
    dest = out / "viral_reads.fastq.gz"
    with gzip.open(src, "rt") as fh, gzip.open(dest, "wt") as o:
        while header := fh.readline():
            rec = header + fh.readline() + fh.readline() + fh.readline()
            if header[1:].split()[0] in ids:
                o.write(rec)
    event("flye viral reads", sample=sampledir.name, reads=len(ids))
    return dest


def flye_contigs(cfg: Config, sampledir: Path, out: Path, threads: int) -> list[tuple[str, float, bool, float, bool]]:
    """(sequence, coverage, circular, copies, multi) per contig, longest first."""
    a = cfg.assemble
    if a.flye_reads == "viral":
        src = viral_reads(cfg, sampledir, out, threads)
    else:
        src = sampledir / {"nonhost": "hostdeplete/reads.nonhost.fastq.gz", "qc": "qc/reads.qc.fastq.gz",
                           "raw": "qc/raw.fastq.gz"}[a.flye_reads]
    if not src.exists():
        raise ToolError(f"{src} not found; for flye_reads: raw, run the qc step with this setting")
    sub = out / "flye_input.fastq.gz"
    total, kept = subsample_fastq(src, sub, a.flye_max_bases, a.flye_seed)
    event("flye input", sample=sampledir.name, bases_total=total, bases_used=kept)
    flye = out / "flye"
    shutil.rmtree(flye, ignore_errors=True)
    run(["flye", f"--{a.flye_mode}", sub, "--meta", "-t", threads, "--out-dir", flye])
    asm = read_fasta(flye / "assembly.fasta")
    info = {}
    for line in open(flye / "assembly_info.txt"):
        if not line.startswith("#"):
            f = line.split("\t")
            info[f[0]] = (float(f[2]), f[3] == "Y")
    collapsed = collapse_multimers(asm, cfg, threads, out) if a.flye_collapse_multimers else \
        {k: (v, 0.0, False) for k, v in asm.items()}
    shutil.rmtree(flye)
    sub.unlink()
    if a.flye_reads == "viral":
        src.unlink()
    rows = [(seq, info[k][0], info[k][1] or copies >= 2, copies, multi)
            for k, (seq, copies, multi) in collapsed.items() if info[k][0] >= a.flye_min_coverage]
    return sorted(rows, key=lambda r: -r[1])


def polish_padded(contigs: list[str], engine, work: Path) -> list[str]:
    """Run engine(target_fa, out_fa) on `contigs` padded with their own ends, then cut each
    back at an anchor k-mer so the circle keeps its junction. A contig under 300 bp, or whose
    anchor is lost or length changes by more than 5 %, is returned unchanged."""
    target, res = work / "polish.fa", work / "polish.out.fa"
    pads = [min(500, len(c) // 3) if len(c) >= 300 else 0 for c in contigs]
    target.write_text("".join(f">c{k}\n{c[-p:] + c + c[:p]}\n" for k, (c, p) in enumerate(zip(contigs, pads)) if p))
    engine(target, res)
    pol = read_fasta(res)
    new = []
    for k, (old, p) in enumerate(zip(contigs, pads)):
        seq = pol.get(f"c{k}", "")
        anchor = seq[p + 10:p + 40]
        q = seq.find(anchor, p + 40) if len(anchor) == 30 else -1
        cut = seq[p + 10:q] if q > 0 else ""
        new.append(cut if 0.95 * len(old) <= len(cut) <= 1.05 * len(old) else old)
    for f in (target, res):
        f.unlink(missing_ok=True)
    return new


def racon_polish(contigs: list[str], reads: Path, rounds: int, threads: int, work: Path) -> list[str]:
    paf = work / "polish.paf"

    def engine(target: Path, res: Path) -> None:
        run(["minimap2", "-x", "map-ont", "-t", threads, "--secondary=no", target, reads], stdout=paf)
        run(["racon", "-t", threads, "-u", reads, paf, target], stdout=res)

    for _ in range(rounds):
        contigs = polish_padded(contigs, engine, work)
    paf.unlink(missing_ok=True)
    return contigs


def medaka_polish(contigs: list[str], reads: Path, model: str, threads: int, work: Path) -> list[str]:
    mdir = work / "medaka"

    def engine(target: Path, res: Path) -> None:
        shutil.rmtree(mdir, ignore_errors=True)
        run(["medaka_consensus", "-i", reads, "-d", target, "-o", mdir, "-m", model, "-t", threads])
        shutil.copy(mdir / "consensus.fasta", res)

    out = polish_padded(contigs, engine, work)
    shutil.rmtree(mdir, ignore_errors=True)
    return out


@transactional(
    "assemble",
    software_provider=build_software_identity,
)
def run_assemble(cfg: Config, sampledir: Path, threads: int, force: bool = False) -> None:
    out = sampledir / "assemble"
    out.mkdir(parents=True, exist_ok=True)
    a = cfg.assemble
    header = "contig\tlength\tcoverage\tcircular\tcirc_support\tmulti_tandem\n"
    contigs: list[tuple[str, float, bool, float, bool]] = []   # sequence, coverage, circular, support, multi
    if a.method == "flye":
        contigs = flye_contigs(cfg, sampledir, out, threads)
    else:
        units = read_fasta(sampledir / "rca" / "units.fasta")
        if len(units) < a.min_units:
            event("too few units; empty assembly", sample=sampledir.name, units=len(units))
        else:
            contigs = [(seq, n, n >= a.circ_min_support, n, False)
                       for seq, n in cluster_units(units, a, threads, out)]
    if contigs and (a.polish_rounds or a.polish_medaka_model):
        src = sampledir / "hostdeplete" / "reads.nonhost.fastq.gz"
        if not src.exists():
            event("polish skipped: no host-depleted reads", sample=sampledir.name, reads=str(src))
        else:
            sub = out / "polish_input.fastq.gz"
            subsample_fastq(src, sub, a.polish_max_bases, a.flye_seed)
            seqs = racon_polish([c[0] for c in contigs], sub, a.polish_rounds, threads, out)
            if a.polish_medaka_model:
                seqs = medaka_polish(seqs, sub, a.polish_medaka_model, threads, out)
            sub.unlink()
            with open(out / "contigs.prepolish.fasta", "w") as fa:
                for i, c in enumerate(contigs, 1):
                    fa.write(f">{sampledir.name}_c{i}\n{c[0]}\n")
            contigs = [(s_, *c[1:]) for s_, c in zip(seqs, contigs)]
            event("polish done", sample=sampledir.name, rounds=a.polish_rounds, medaka=a.polish_medaka_model, contigs=len(contigs))
    with open(out / "contigs.fasta", "w") as fa, open(out / "contigs.tsv", "w") as tsv:
        tsv.write(header)
        for i, (seq, cov, circ, support, multi) in enumerate(contigs, 1):
            name = f"{sampledir.name}_c{i}"
            fa.write(f">{name}\n{seq}\n")
            tsv.write(f"{name}\t{len(seq)}\t{cov:g}\t{circ}\t{support:g}\t{multi}\n")
    event("assemble stats", sample=sampledir.name, contigs=len(contigs), method=a.method)
