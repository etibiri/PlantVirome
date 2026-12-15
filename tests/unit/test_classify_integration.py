"""End-to-end scientific contract tests for Classify.

DIAMOND output is controlled while the actual Classify workflow,
alignment parsing, taxonomic resolution and TSV generation are
exercised. TaxonKit is real unless failure injection is explicit.
"""

import csv
import shutil

from pathlib import Path

import pytest

from plantvirome.config import Config
from plantvirome.steps import classify


ToolError = classify.ToolError

pytestmark = pytest.mark.skipif(
    not shutil.which("taxonkit"),
    reason="taxonkit missing",
)


# ============================================================
# FIXTURES
# ============================================================

@pytest.fixture
def classification_case(tmp_path):

    taxdump = tmp_path / "taxdump"

    taxdump.mkdir()

    nodes = [
        (1, 1, "no rank"),
        (2, 1, "superkingdom"),
        (10, 2, "family"),
        (11, 10, "genus"),
        (12, 10, "genus"),
        (20, 2, "family"),
        (21, 20, "genus"),
        (22, 20, "genus"),
    ]

    names = {
        1: "root",
        2: "Viruses",
        10: "FamilyA",
        11: "GenusA1",
        12: "GenusA2",
        20: "FamilyB",
        21: "GenusB1",
        22: "GenusB2",
    }

    (taxdump / "nodes.dmp").write_text(
        "".join(
            f"{taxid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n"
            for taxid, parent, rank in nodes
        )
    )

    (taxdump / "names.dmp").write_text(
        "".join(
            f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n"
            for taxid, name in names.items()
        )
    )

    (taxdump / "merged.dmp").write_text(
        "111\t|\t11\t|\n"
    )

    (taxdump / "delnodes.dmp").write_text(
        "222\t|\n"
    )

    # The DIAMOND executable is replaced in these tests.
    # This is deliberately not a valid DIAMOND database.

    database = tmp_path / "viral.dmnd"

    database.write_bytes(b"controlled-diamond-fixture")

    sample = tmp_path / "sample01"

    assembly = sample / "assemble"

    assembly.mkdir(parents=True)

    contigs = assembly / "contigs.fasta"

    cfg = Config.model_validate({
        "databases": {
            "viral_protein": database,
            "taxdump": taxdump,
        },
    })

    return {
        "cfg": cfg,
        "sample": sample,
        "contigs": contigs,
        "output": sample / "classify",
        "database": database,
        "taxdump": taxdump,
    }


def write_contigs(case, names):

    case["contigs"].write_text(
        "".join(
            f">{name}\n{'ACGT' * 300}\n"
            for name in names
        )
    )


def hit(
    contig,
    taxids,
    *,
    pident=95,
    bitscore=500,
    evalue="1e-100",
    start=1,
    end=900,
):

    return (
        contig,
        f"protein_{contig}",
        pident,
        300,
        start,
        end,
        1200,
        bitscore,
        evalue,
        taxids,
    )


def inject_diamond(monkeypatch, rows):

    calls = []

    def fake_run(cmd, **kwargs):

        assert cmd[:2] == ["diamond", "blastx"]

        calls.append(list(cmd))

        output = Path(
            cmd[cmd.index("-o") + 1]
        )

        output.write_text(
            "".join(
                "\t".join(map(str, row)) + "\n"
                for row in rows
            )
        )

    monkeypatch.setattr(
        classify,
        "run",
        fake_run,
    )

    return calls


def execute(case):

    classify.run_classify(
        case["cfg"],
        case["sample"],
        2,
    )


def read_taxonomy(case):

    path = (
        case["output"] / "taxonomy.tsv"
    )

    with path.open(newline="") as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        assert reader.fieldnames == classify.HEADER

        rows = list(reader)

    assert all(
        None not in row
        and all(value is not None for value in row.values())
        for row in rows
    )

    assert len({row["contig"] for row in rows}) == len(rows)

    return {
        row["contig"]: row
        for row in rows
    }


def assert_completed(case):

    assert (
        case["output"] / ".done"
    ).is_file()


def assert_not_completed(case):

    assert not (
        case["output"] / ".done"
    ).exists()


def assert_unclassified(row):

    assert row["taxid"] == "0"
    assert row["name"] == "unclassified"
    assert row["rank"] == ""
    assert row["lineage"] == ""
    assert row["tier"] == "unclassified"


# ============================================================
# CLS-INT-01: NOMINAL MULTI-CONTIG CLASSIFICATION
# ============================================================

def test_nominal_multiple_contigs(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B", "C"])

    calls = inject_diamond(
        monkeypatch,
        [
            hit("A", "11;12"),
            hit("B", "11"),
            hit("C", "21;22"),
        ],
    )

    execute(case)

    rows = read_taxonomy(case)

    assert list(rows) == ["A", "B", "C"]

    assert rows["A"]["taxid"] == "10"
    assert rows["A"]["name"] == "FamilyA"
    assert rows["A"]["rank"] == "family"

    assert rows["B"]["taxid"] == "11"
    assert rows["B"]["name"] == "GenusA1"

    assert rows["C"]["taxid"] == "20"
    assert rows["C"]["name"] == "FamilyB"

    assert all(
        row["tier"] == "close"
        for row in rows.values()
    )

    assert len(calls) == 1

    assert_completed(case)


# ============================================================
# CLS-INT-02: EMPTY MIDDLE TAXID SET
# ============================================================

def test_empty_middle_taxids_do_not_shift_classification(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B", "C"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", "11;12"),
            hit("B", "0", pident=92),
            hit("C", "21;22"),
        ],
    )

    execute(case)

    rows = read_taxonomy(case)

    assert list(rows) == ["A", "B", "C"]

    assert rows["A"]["taxid"] == "10"

    assert_unclassified(rows["B"])

    assert rows["B"]["best_pident"] == "92.0"
    assert rows["B"]["query_cover"] == "0.75"
    assert rows["B"]["evalue"] == "1.0e-100"

    assert rows["C"]["taxid"] == "20"

    assert_completed(case)


# ============================================================
# CLS-INT-03: UNKNOWN TAXID
# ============================================================

def test_unknown_taxid_is_unclassified(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B", "C"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", "11"),
            hit("B", "999999", pident=97),
            hit("C", "21"),
        ],
    )

    execute(case)

    rows = read_taxonomy(case)

    assert rows["A"]["taxid"] == "11"

    assert_unclassified(rows["B"])

    assert rows["B"]["best_pident"] == "97.0"

    assert rows["C"]["taxid"] == "21"

    assert_completed(case)


# ============================================================
# CLS-INT-04: GLOBAL ABSENCE OF TAXIDS
# ============================================================

def test_database_without_taxids_is_rejected(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", "0"),
            hit("B", "0"),
        ],
    )

    with pytest.raises(
        ToolError,
        match="DIAMOND hits carry no taxids",
    ):

        execute(case)

    assert_not_completed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()


# ============================================================
# CLS-INT-05 / 06: INCOMPLETE TAXONKIT OUTPUTS
# ============================================================

@pytest.mark.parametrize(
    "stage, message",
    [
        (
            "lca",
            "Missing TaxonKit LCA results",
        ),
        (
            "lineage",
            "Missing TaxonKit lineage results",
        ),
    ],
)
def test_incomplete_taxonkit_output_prevents_completion(
    classification_case,
    monkeypatch,
    stage,
    message,
):

    case = classification_case

    write_contigs(case, ["A", "B"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", "11"),
            hit("B", "21"),
        ],
    )

    original_taxonkit = classify.taxonkit

    def incomplete_taxonkit(args, lines, taxdump):

        rows = original_taxonkit(
            args,
            lines,
            taxdump,
        )

        if args[0] == stage:

            return rows[:-1]

        return rows

    monkeypatch.setattr(
        classify,
        "taxonkit",
        incomplete_taxonkit,
    )

    with pytest.raises(ToolError, match=message):

        execute(case)

    assert_not_completed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()


# ============================================================
# CLS-INT-07: NO DIAMOND HIT
# ============================================================

def test_no_diamond_hits_is_valid(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B"])

    calls = inject_diamond(
        monkeypatch,
        [],
    )

    def unexpected_taxonkit(*args, **kwargs):

        pytest.fail(
            "TaxonKit must not run when there are no hits"
        )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        unexpected_taxonkit,
    )

    execute(case)

    rows = read_taxonomy(case)

    assert list(rows) == ["A", "B"]

    for row in rows.values():

        assert_unclassified(row)

        assert row["best_pident"] == ""
        assert row["query_cover"] == ""
        assert row["evalue"] == ""

    raw = case["output"] / "diamond.tsv"

    assert raw.is_file()

    assert raw.stat().st_size == 0

    assert len(calls) == 1

    assert_completed(case)


# ============================================================
# CLS-INT-08: EMPTY ASSEMBLY
# ============================================================

def test_empty_fasta_is_valid(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, [])

    def unexpected(*args, **kwargs):

        pytest.fail(
            "External tools must not run for an empty assembly"
        )

    monkeypatch.setattr(
        classify,
        "run",
        unexpected,
    )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        unexpected,
    )

    execute(case)

    assert read_taxonomy(case) == {}

    taxonomy = (
        case["output"] / "taxonomy.tsv"
    )

    assert taxonomy.read_text() == (
        "\t".join(classify.HEADER) + "\n"
    )

    assert not (
        case["output"] / "diamond.tsv"
    ).exists()

    assert_completed(case)


# ============================================================
# CLS-INT-09: UNRESOLVED TAXONOMY WITH STRONG HOMOLOGY
# ============================================================

def test_unresolved_taxonomy_preserves_homology_statistics(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A"])

    inject_diamond(
        monkeypatch,
        [
            hit(
                "A",
                "999999",
                pident=99,
                evalue="1e-120",
            ),
        ],
    )

    execute(case)

    row = read_taxonomy(case)["A"]

    assert_unclassified(row)

    assert row["best_pident"] == "99.0"
    assert row["query_cover"] == "0.75"
    assert row["evalue"] == "1.0e-120"

    assert_completed(case)


# ============================================================
# CLS-INT-10: HISTORICAL LOW-IDENTITY POLICY
# ============================================================

def test_low_identity_preserves_historical_behavior(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A"])

    inject_diamond(
        monkeypatch,
        [
            hit(
                "A",
                "11",
                pident=30,
                bitscore=120,
                evalue="1e-10",
            ),
        ],
    )

    execute(case)

    row = read_taxonomy(case)["A"]

    assert_unclassified(row)

    assert row["best_pident"] == "30.0"
    assert row["query_cover"] == "0.75"
    assert row["evalue"] == ""

    assert_completed(case)


# ============================================================
# CLS-INT-11 / 12 / 13: TAXONOMIC EDGE CASES
# ============================================================

@pytest.mark.parametrize(
    "input_taxid, expected_taxid, name, rank, expected_tier",
    [
        (
            "111",
            "11",
            "GenusA1",
            "genus",
            "close",
        ),
        (
            "222",
            "0",
            "unclassified",
            "",
            "unclassified",
        ),
        (
            "1",
            "1",
            "root",
            "no rank",
            "close",
        ),
    ],
)
def test_taxonomic_edge_case_integration(
    classification_case,
    monkeypatch,
    input_taxid,
    expected_taxid,
    name,
    rank,
    expected_tier,
):

    case = classification_case

    write_contigs(case, ["A"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", input_taxid),
        ],
    )

    execute(case)

    row = read_taxonomy(case)["A"]

    assert row["taxid"] == expected_taxid
    assert row["name"] == name
    assert row["rank"] == rank
    assert row["tier"] == expected_tier

    assert_completed(case)


# ============================================================
# CLS-INT-14: TAXIDS EXCLUDED BY TOP_PCT
# ============================================================

def test_taxids_outside_top_window_do_not_shift_results(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A", "B", "C"])

    inject_diamond(
        monkeypatch,
        [
            hit("A", "11"),

            # B has a high-scoring hit without a taxid.
            hit("B", "0", bitscore=500),

            # Its annotated hit lies outside top_pct=10.
            hit(
                "B",
                "12",
                bitscore=100,
                pident=60,
            ),

            hit("C", "21"),
        ],
    )

    execute(case)

    rows = read_taxonomy(case)

    assert rows["A"]["taxid"] == "11"

    assert_unclassified(rows["B"])

    assert rows["C"]["taxid"] == "21"

    assert_completed(case)


# ============================================================
# CLS-INT-15: DIAMOND FAILURE
# ============================================================

def test_diamond_failure_prevents_completion(
    classification_case,
    monkeypatch,
):

    case = classification_case

    write_contigs(case, ["A"])

    def failing_diamond(*args, **kwargs):

        raise ToolError(
            "Injected DIAMOND failure"
        )

    monkeypatch.setattr(
        classify,
        "run",
        failing_diamond,
    )

    with pytest.raises(
        ToolError,
        match="Injected DIAMOND failure",
    ):

        execute(case)

    assert_not_completed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()
