"""Scientific integrity tests for Classify LCA and lineage mapping."""

import shutil

import pytest

from plantvirome.steps import classify


ToolError = classify.ToolError


EXPECTED = {
    "query_000000001": "11 12",
    "query_000000003": "21 22",
}

VALID_ROWS = [
    ["query_000000001", "11 12", "10"],
    ["query_000000003", "21 22", "20"],
]

VALID_MAPPING = {
    "query_000000001": "10",
    "query_000000003": "20",
}


# ============================================================
# LCA RESULT PARSING
# ============================================================

def test_parse_lca_nominal():

    assert classify.parse_lca_results(
        VALID_ROWS,
        EXPECTED,
    ) == VALID_MAPPING


def test_parse_lca_permuted_results():

    assert classify.parse_lca_results(
        list(reversed(VALID_ROWS)),
        EXPECTED,
    ) == VALID_MAPPING


@pytest.mark.parametrize(
    "rows, message",
    [
        (
            VALID_ROWS[:1],
            "Missing TaxonKit LCA results",
        ),
        (
            VALID_ROWS + [VALID_ROWS[0]],
            "Duplicate TaxonKit LCA query ID",
        ),
        (
            VALID_ROWS + [["unexpected", "11", "11"]],
            "Unexpected TaxonKit LCA query ID",
        ),
        (
            [["query_000000001", "10"]],
            "Unexpected TaxonKit LCA output",
        ),
        (
            [
                ["query_000000001", "11 12", "invalid"],
                VALID_ROWS[1],
            ],
            "Invalid TaxonKit LCA taxid",
        ),
        (
            [
                ["query_000000001", "11 12", "-1"],
                VALID_ROWS[1],
            ],
            "Invalid TaxonKit LCA taxid",
        ),
        (
            [
                ["query_000000001", "21 22", "20"],
                VALID_ROWS[1],
            ],
            "TaxonKit LCA input mismatch",
        ),
    ],
)
def test_invalid_lca_results_rejected(rows, message):

    with pytest.raises(ToolError, match=message):

        classify.parse_lca_results(rows, EXPECTED)


def test_parse_zero_lca():

    rows = [
        ["query_000000001", "11 12", "0"],
        VALID_ROWS[1],
    ]

    result = classify.parse_lca_results(
        rows,
        EXPECTED,
    )

    assert result["query_000000001"] == "0"


def test_parse_lca_normalizes_numeric_output():

    rows = [
        ["query_000000001", "11 12", "0010"],
        VALID_ROWS[1],
    ]

    assert classify.parse_lca_results(
        rows,
        EXPECTED,
    ) == VALID_MAPPING


def test_parse_empty_lca():

    assert classify.parse_lca_results([], {}) == {}


# ============================================================
# CONTIG-LCA ASSOCIATION
# ============================================================

def test_empty_taxid_set_preserves_contig_association(
    monkeypatch,
    tmp_path,
):

    summaries = {
        "contig_A": {"taxids": {"11", "12"}},
        "contig_B": {"taxids": set()},
        "contig_C": {"taxids": {"21", "22"}},
    }

    def fake_taxonkit(args, lines, taxdump):

        assert args == [
            "lca",
            "--taxids-field",
            "2",
            "--keep-invalid",
        ]

        assert lines == [
            "query_000000001\t11 12",
            "query_000000003\t21 22",
        ]

        return list(reversed(VALID_ROWS))

    monkeypatch.setattr(
        classify,
        "taxonkit",
        fake_taxonkit,
    )

    assert classify.resolve_lca(
        summaries,
        tmp_path,
    ) == {
        "contig_A": "10",
        "contig_B": "0",
        "contig_C": "20",
    }


@pytest.mark.parametrize(
    "summaries, expected",
    [
        ({}, {}),
        (
            {"contig_A": {"taxids": set()}},
            {"contig_A": "0"},
        ),
        (
            {
                "contig_A": {"taxids": set()},
                "contig_B": {"taxids": set()},
            },
            {
                "contig_A": "0",
                "contig_B": "0",
            },
        ),
    ],
)
def test_empty_lca_requests_do_not_call_taxonkit(
    monkeypatch,
    tmp_path,
    summaries,
    expected,
):

    def unexpected(*args, **kwargs):

        pytest.fail(
            "TaxonKit should not receive empty LCA requests"
        )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        unexpected,
    )

    assert classify.resolve_lca(
        summaries,
        tmp_path,
    ) == expected


@pytest.mark.parametrize(
    "taxid",
    ["invalid", "-1", "0", "", 11],
)
def test_invalid_input_taxids_rejected(
    tmp_path,
    taxid,
):

    with pytest.raises(
        ToolError,
        match="Invalid input taxid",
    ):

        classify.resolve_lca(
            {"contig_A": {"taxids": {taxid}}},
            tmp_path,
        )


def test_normalized_taxids_are_sorted_and_deduplicated(
    monkeypatch,
    tmp_path,
):

    def fake_taxonkit(args, lines, taxdump):

        assert lines == [
            "query_000000001\t2 11 20"
        ]

        return [
            ["query_000000001", "2 11 20", "2"]
        ]

    monkeypatch.setattr(
        classify,
        "taxonkit",
        fake_taxonkit,
    )

    result = classify.resolve_lca(
        {
            "contig_A": {
                "taxids": {
                    "20",
                    "11",
                    "011",
                    "2",
                }
            }
        },
        tmp_path,
    )

    assert result == {"contig_A": "2"}


# ============================================================
# LINEAGE INTEGRITY
# ============================================================

def test_lineage_mapping_independent_of_output_order(
    monkeypatch,
    tmp_path,
):

    def fake_taxonkit(args, lines, taxdump):

        assert args == [
            "lineage",
            "-n",
            "-r",
            "-c",
        ]

        assert lines == ["10", "20"]

        return [
            [
                "20", "20",
                "Viruses;FamilyB",
                "FamilyB",
                "family",
            ],
            [
                "10", "10",
                "Viruses;FamilyA",
                "FamilyA",
                "family",
            ],
        ]

    monkeypatch.setattr(
        classify,
        "taxonkit",
        fake_taxonkit,
    )

    assert classify.resolve_lineage(
        {
            "contig_A": "10",
            "contig_B": "0",
            "contig_C": "20",
        },
        tmp_path,
    ) == {
        "10": ["Viruses;FamilyA", "FamilyA", "family"],
        "20": ["Viruses;FamilyB", "FamilyB", "family"],
    }


def test_unresolved_lineage_does_not_call_taxonkit(
    monkeypatch,
    tmp_path,
):

    def unexpected(*args, **kwargs):

        pytest.fail(
            "TaxonKit lineage should not receive taxid zero"
        )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        unexpected,
    )

    assert classify.resolve_lineage(
        {"contig_A": "0"},
        tmp_path,
    ) == {}


@pytest.mark.parametrize(
    "rows, message",
    [
        (
            [],
            "Missing TaxonKit lineage results",
        ),
        (
            [["10", "-1", "", "", ""]],
            "Unresolved or inconsistent lineage",
        ),
        (
            [["10", "0", "", "", ""]],
            "Unresolved or inconsistent lineage",
        ),
        (
            [["10", "11", "Lineage", "Name", "genus"]],
            "Unresolved or inconsistent lineage",
        ),
        (
            [["999", "999", "Lineage", "Name", "genus"]],
            "Unexpected TaxonKit lineage taxid",
        ),
        (
            [["10", "10", "Lineage", "", "family"]],
            "Incomplete TaxonKit lineage",
        ),
        (
            [["10", "10", "Lineage", "FamilyA", ""]],
            "Incomplete TaxonKit lineage",
        ),
        (
            [["10", "10", "Lineage", "FamilyA"]],
            "Unexpected TaxonKit lineage output",
        ),
        (
            [
                ["10", "10", "Lineage", "FamilyA", "family"],
                ["10", "10", "Lineage", "FamilyA", "family"],
            ],
            "Duplicate TaxonKit lineage taxid",
        ),
    ],
)
def test_invalid_lineage_results_rejected(
    monkeypatch,
    tmp_path,
    rows,
    message,
):

    monkeypatch.setattr(
        classify,
        "taxonkit",
        lambda *args: rows,
    )

    with pytest.raises(ToolError, match=message):

        classify.resolve_lineage(
            {"contig_A": "10"},
            tmp_path,
        )


# ============================================================
# SYNTHETIC TAXONOMIC REFERENCE
# ============================================================

@pytest.fixture
def tiny_taxdump(tmp_path):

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

    return taxdump


requires_taxonkit = pytest.mark.skipif(
    not shutil.which("taxonkit"),
    reason="taxonkit missing",
)


# ============================================================
# REAL TAXONKIT INTEGRATION
# ============================================================

@requires_taxonkit
def test_real_taxonkit_empty_middle(tiny_taxdump):

    summaries = {
        "contig_A": {"taxids": {"11", "12"}},
        "contig_B": {"taxids": set()},
        "contig_C": {"taxids": {"21", "22"}},
    }

    assert classify.resolve_lca(
        summaries,
        tiny_taxdump,
    ) == {
        "contig_A": "10",
        "contig_B": "0",
        "contig_C": "20",
    }


@requires_taxonkit
@pytest.mark.parametrize(
    "taxids, expected",
    [
        ({"1"}, "1"),
        ({"111"}, "11"),
        ({"222"}, "0"),
        ({"111", "12"}, "10"),
        ({"11", "222"}, "0"),
        ({"11", "21"}, "2"),
        ({"999999"}, "0"),
    ],
)
def test_real_taxonkit_edge_cases(
    tiny_taxdump,
    taxids,
    expected,
):

    result = classify.resolve_lca(
        {
            "contig_A": {
                "taxids": taxids,
            },
        },
        tiny_taxdump,
    )

    assert result == {
        "contig_A": expected,
    }


@requires_taxonkit
def test_real_taxonkit_merged_taxid_lineage(
    tiny_taxdump,
):

    lca = classify.resolve_lca(
        {
            "contig_A": {
                "taxids": {"111"},
            },
        },
        tiny_taxdump,
    )

    assert lca == {"contig_A": "11"}

    info = classify.resolve_lineage(
        lca,
        tiny_taxdump,
    )

    assert info == {
        "11": [
            "Viruses;FamilyA;GenusA1",
            "GenusA1",
            "genus",
        ],
    }


@requires_taxonkit
def test_real_taxonkit_root_lineage(
    tiny_taxdump,
):

    info = classify.resolve_lineage(
        {"contig_A": "1"},
        tiny_taxdump,
    )

    assert info == {
        "1": ["root", "root", "no rank"],
    }


@requires_taxonkit
def test_real_taxonkit_multiple_contigs_and_lineages(
    tiny_taxdump,
):

    summaries = {
        "contig_A": {"taxids": {"11", "12"}},
        "contig_B": {"taxids": set()},
        "contig_C": {"taxids": {"21", "22"}},
        "contig_D": {"taxids": {"999999"}},
        "contig_E": {"taxids": {"111"}},
        "contig_F": {"taxids": {"222"}},
    }

    lca = classify.resolve_lca(
        summaries,
        tiny_taxdump,
    )

    assert lca == {
        "contig_A": "10",
        "contig_B": "0",
        "contig_C": "20",
        "contig_D": "0",
        "contig_E": "11",
        "contig_F": "0",
    }

    info = classify.resolve_lineage(
        lca,
        tiny_taxdump,
    )

    assert set(info) == {"10", "11", "20"}

    assert info["10"][1] == "FamilyA"

    assert info["11"][1] == "GenusA1"

    assert info["20"][1] == "FamilyB"
