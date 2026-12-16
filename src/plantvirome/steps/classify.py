"""Step 5: contig classification by protein homology (DIAMOND blastx) + LCA (taxonkit).

Protein-level search is used because divergent plant viruses share little
nucleotide identity. Contigs without a hit stay "unclassified": they may be
novel viruses, satellites without proteins, or host/organelle sequence.
"""
import re
import subprocess
from collections import defaultdict
from pathlib import Path

from ..config import Config
from ..logging import event
from ..provenance import capture_subprocess
from ..runner import ToolError, run
from ..resource_validation import (
    ResourceValidationError,
    validate_classify_resources,
)
from ..software_identity import build_software_identity
from ..transactional import transactional
from .assemble import read_fasta

HEADER = ["contig", "length", "taxid", "name", "rank", "lineage",
          "best_pident", "query_cover", "evalue", "tier"]
COLS = "qseqid sseqid pident length qstart qend qlen bitscore evalue staxids".split()


def parse_hits(path: Path) -> dict[str, list[dict]]:
    hits: dict[str, list[dict]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = dict(zip(COLS, line.rstrip("\n").split("\t")))
            hits[f["qseqid"]].append({
                "pident": float(f["pident"]), "bits": float(f["bitscore"]),
                "evalue": float(f["evalue"]), "qlen": int(f["qlen"]),
                "span": tuple(sorted((int(f["qstart"]), int(f["qend"])))),
                "taxids": {t for t in f["staxids"].split(";") if t and t != "0"}})
    return hits


def summarize(hits: list[dict], top_pct: float) -> dict:
    """Best hit stats, taxids of the top-scoring hits (for LCA), and query coverage."""
    best = max(hits, key=lambda h: h["bits"])
    keep = [h for h in hits if h["bits"] >= best["bits"] * (1 - top_pct / 100)]
    covered, end = 0, 0
    for s, e in sorted(h["span"] for h in hits):
        covered += max(0, e - max(s - 1, end))
        end = max(end, e)
    return {"pident": best["pident"], "evalue": best["evalue"],
            "cover": min(1.0, covered / best["qlen"]),
            "taxids": set().union(*(h["taxids"] for h in keep))}


def tier(pident: float, tiers: list[tuple[float, str]]) -> str:
    for min_id, label in sorted(tiers, reverse=True):
        if pident >= min_id:
            return label
    return "unclassified"


def taxonkit(args: list[str], lines: list[str], taxdump: Path) -> list[list[str]]:
    out = capture_subprocess(["taxonkit", *args, "--data-dir", str(taxdump)], input="\n".join(lines) + "\n",
                         capture_output=True, text=True)
    if out.returncode:
        raise ToolError(f"taxonkit failed: {out.stderr[-1000:]}")
    return [l.split("\t") for l in out.stdout.splitlines()]


def parse_lca_results(
    rows: list[list[str]],
    expected: dict[str, str],
) -> dict[str, str]:
    """Validate and associate TaxonKit LCA results by query ID."""
    observed = {}

    for row in rows:
        if len(row) != 3:
            raise ToolError(
                f"Unexpected TaxonKit LCA output: {row!r}"
            )

        query_id, echoed_taxids, taxid = row

        if query_id not in expected:
            raise ToolError(
                f"Unexpected TaxonKit LCA query ID: {query_id}"
            )

        if query_id in observed:
            raise ToolError(
                f"Duplicate TaxonKit LCA query ID: {query_id}"
            )

        if echoed_taxids != expected[query_id]:
            raise ToolError(
                f"TaxonKit LCA input mismatch: {query_id}"
            )

        if re.fullmatch(r"[0-9]+", taxid) is None:
            raise ToolError(
                f"Invalid TaxonKit LCA taxid: {taxid!r}"
            )

        observed[query_id] = str(int(taxid))

    missing = set(expected) - set(observed)

    if missing:
        raise ToolError(
            "Missing TaxonKit LCA results: "
            + ", ".join(sorted(missing))
        )

    return observed


def resolve_lca(
    summaries: dict[str, dict],
    taxdump: Path,
) -> dict[str, str]:
    """Resolve one LCA per contig without positional association."""
    resolved = {
        contig: "0"
        for contig in summaries
    }

    expected = {}
    query_to_contig = {}

    for index, (contig, summary) in enumerate(
        summaries.items(), start=1
    ):
        taxids = summary["taxids"]

        if not taxids:
            continue

        if any(
            not isinstance(taxid, str)
            or re.fullmatch(r"[0-9]+", taxid) is None
            or int(taxid) <= 0
            for taxid in taxids
        ):
            raise ToolError(
                f"Invalid input taxid for contig: {contig}"
            )

        query_id = f"query_{index:09d}"

        normalized = {
            str(int(taxid))
            for taxid in taxids
        }

        expected[query_id] = " ".join(
            sorted(normalized, key=int)
        )

        query_to_contig[query_id] = contig

    if not expected:
        return resolved

    rows = taxonkit(
        ["lca", "--taxids-field", "2", "--keep-invalid"],
        [
            f"{query_id}\t{taxids}"
            for query_id, taxids in expected.items()
        ],
        taxdump,
    )

    observed = parse_lca_results(rows, expected)

    for query_id, taxid in observed.items():
        resolved[query_to_contig[query_id]] = taxid

    return resolved


def resolve_lineage(
    lca: dict[str, str],
    taxdump: Path,
) -> dict[str, list[str]]:
    """Resolve and validate lineage information for positive LCA taxids."""
    expected = set(lca.values()) - {"0"}

    if not expected:
        return {}

    rows = taxonkit(
        ["lineage", "-n", "-r", "-c"],
        sorted(expected, key=int),
        taxdump,
    )

    observed = {}

    for row in rows:
        if len(row) != 5:
            raise ToolError(
                f"Unexpected TaxonKit lineage output: {row!r}"
            )

        taxid, status, lineage, name, rank = row

        if taxid not in expected:
            raise ToolError(
                f"Unexpected TaxonKit lineage taxid: {taxid}"
            )

        if taxid in observed:
            raise ToolError(
                f"Duplicate TaxonKit lineage taxid: {taxid}"
            )

        if status != taxid:
            raise ToolError(
                f"Unresolved or inconsistent lineage for taxid "
                f"{taxid}: status={status}"
            )

        if not name or not rank:
            raise ToolError(
                f"Incomplete TaxonKit lineage for taxid: {taxid}"
            )

        observed[taxid] = [lineage, name, rank]

    missing = expected - set(observed)

    if missing:
        raise ToolError(
            "Missing TaxonKit lineage results: "
            + ", ".join(sorted(missing))
        )

    return observed


@transactional(
    "classify",
    software_provider=build_software_identity,
)
def run_classify(cfg: Config, sampledir: Path, threads: int, force: bool = False) -> None:
    out = sampledir / "classify"
    out.mkdir(parents=True, exist_ok=True)
    try:
        db, taxdump = cfg.databases["viral_protein"], cfg.databases["taxdump"]
    except KeyError as e:
        raise ToolError(f"config databases.{e.args[0]} is required for classify") from None
    try:
        validate_classify_resources(db, taxdump)
    except ResourceValidationError as exc:
        raise ToolError(
            f"Invalid Classify resources: {exc}"
        ) from exc

    contigs = sampledir / "assemble" / "contigs.fasta"
    lengths = {k: len(v) for k, v in read_fasta(contigs).items()}
    c = cfg.classify
    tsv = out / "taxonomy.tsv"
    hits: dict[str, list[dict]] = {}
    if lengths:
        raw = out / "diamond.tsv"
        run(["diamond", "blastx", f"--{c.sensitivity}", "-d", db, "-q", contigs, "-o", raw,
             "--outfmt", "6", *COLS, "-e", c.evalue, "-p", threads, "--frameshift", 15,
             "--max-target-seqs", 25])
        if not raw.is_file():
            raise ToolError(
                "DIAMOND did not produce the expected diamond.tsv"
            )
        hits = parse_hits(raw)
        if hits and not any(h["taxids"] for hs in hits.values() for h in hs):
            raise ToolError("DIAMOND hits carry no taxids: build the database with "
                            "--taxonmap and --taxonnodes")

    summ = {k: summarize(v, c.top_pct) for k, v in hits.items()}
    lca = resolve_lca(summ, taxdump)
    info = resolve_lineage(lca, taxdump)

    with open(tsv, "w") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for contig, length in lengths.items():
            s = summ.get(contig)
            taxid = lca.get(contig, "0")
            t = (
                tier(s["pident"], c.tiers)
                if s and taxid != "0"
                else "unclassified"
            )
            if s and t != "unclassified":
                lineage, name, rank = info[taxid]
                row = [taxid, name, rank, lineage, f"{s['pident']:.1f}", f"{s['cover']:.2f}", f"{s['evalue']:.1e}"]
            else:
                row = [
                    "0", "unclassified", "", "",
                    f"{s['pident']:.1f}" if s else "",
                    f"{s['cover']:.2f}" if s else "",
                    f"{s['evalue']:.1e}"
                    if s and taxid == "0"
                    else "",
                ]
            fh.write("\t".join([contig, str(length), *row, t]) + "\n")
    event("classify done", sample=sampledir.name, contigs=len(lengths), with_hits=len(summ))
