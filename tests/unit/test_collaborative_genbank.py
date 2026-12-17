"""Regression tests for collaborative GenBank integrity fixes."""

import csv

import pytest

from plantvirome.config import Config

from plantvirome.steps import genbank


def read_table(path):

    with path.open() as handle:

        return list(
            csv.DictReader(
                handle,
                delimiter="\t",
            )
        )


def fasta_ids(path):

    return [
        line[1:].split()[0]
        for line in path.read_text().splitlines()
        if line.startswith(">")
    ]


def prepare_sample(
    root,
    sample,
    contigs,
    *,
    ref_origin="0",
):

    base = root / sample

    for step in (
        "assemble",
        "classify",
        "abundance",
        "species",
    ):

        (base / step).mkdir(
            parents=True,
            exist_ok=True,
        )

    (base / "assemble/contigs.fasta").write_text(
        "".join(
            f">{contig}\n{seq}\n"
            for contig, seq in contigs.items()
        )
    )

    (base / "assemble/contigs.tsv").write_text(
        "contig\tlength\tcoverage\tcircular\tcirc_support\n"
        + "".join(
            f"{contig}\t{len(seq)}\t90\tTrue\t5\n"
            for contig, seq in contigs.items()
        )
    )

    (base / "classify/taxonomy.tsv").write_text(
        "contig\tname\trank\ttier\tlineage\n"
        + "".join(
            f"{contig}\tSynthetic virus\tspecies\t"
            "close\tViruses\n"
            for contig in contigs
        )
    )

    (base / "abundance/abundance.tsv").write_text(
        "contig\tlength\treads\tmean_depth\t"
        "depth_cv\tbreadth\tdetected\t"
        "rel_abundance\tchimeric_reads\n"
        + "".join(
            f"{contig}\t{len(seq)}\t50\t100\t"
            "0.1\t1\tTrue\t1\t0\n"
            for contig, seq in contigs.items()
        )
    )

    (base / "species/species.tsv").write_text(
        "contig\tlength\tbest_ref\tspecies\t"
        "taxid\tcomponent\tidentity\tcover\tcall\t"
        "caveat\tref_strand\tref_origin\n"
        + "".join(
            f"{contig}\t{len(seq)}\tR1\tSynthetic virus\t"
            "11\tA\t0.99\t1.0\tknown_species\t\t+\t"
            f"{ref_origin}\n"
            for contig, seq in contigs.items()
        )
    )

    return base


@pytest.fixture
def config(monkeypatch):

    def mock_orfs(seq, min_aa):

        return [{
            "begin": 1,
            "end": 303,
            "strand": 1,
            "protein": "M" + ("A" * 100),
            "partial_begin": False,
            "partial_end": False,
        }]

    monkeypatch.setattr(
        genbank,
        "find_orfs",
        mock_orfs,
    )

    return Config.model_validate({
        "genbank": {
            "origin_motif": "TAATATTAC",
            "origin_offset": 7,
            "orient_by_reference": True,
        }
    })


def test_genbank_nominal_reference_origin(
    tmp_path,
    config,
):

    sample = prepare_sample(
        tmp_path,
        "sample01",
        {"contig_001": "A" * 2700},
        ref_origin="0",
    )

    genbank.run_genbank(config, sample)

    row = read_table(
        sample / "genbank/contigs.qc.tsv"
    )[0]

    assert row["status"] == "submit"

    assert "origin_from_reference" in row["reasons"]

    assert len(
        fasta_ids(
            sample / "genbank/submission.fsa"
        )
    ) == 1


@pytest.mark.parametrize(
    "origin",
    [
        "",
        "invalid",
        "-1",
        "2700",
        "99999",
    ],
)
def test_genbank_invalid_reference_origin_not_certified(
    tmp_path,
    config,
    origin,
):

    sample = prepare_sample(
        tmp_path,
        "sample01",
        {"contig_001": "A" * 2700},
        ref_origin=origin,
    )

    genbank.run_genbank(
        config,
        sample,
    )

    row = read_table(
        sample / "genbank/contigs.qc.tsv"
    )[0]

    assert "origin_from_reference" not in row["reasons"]

    assert row["status"] in {
        "review",
        "reject",
    }

    assert fasta_ids(
        sample / "genbank/submission.fsa"
    ) == []


def test_genbank_sequence_id_collision(
    tmp_path,
    config,
):

    sample = prepare_sample(
        tmp_path,
        "sample01",
        {
            "assembly_A_001": "A" * 2700,
            "assembly_B_001": "C" * 2700,
        },
    )

    genbank.run_genbank(
        config,
        sample,
    )

    identifiers = fasta_ids(
        sample / "genbank/submission.fsa"
    )

    qc = read_table(
        sample / "genbank/contigs.qc.tsv"
    )

    assert len(qc) == 2

    assert len(identifiers) == len(
        set(identifiers)
    )

    for row in qc:

        if row["status"] == "submit":

            assert row["seqid"] in identifiers


def test_genbank_identifiers_consistent_across_formats(
    tmp_path,
    config,
):

    sample = prepare_sample(
        tmp_path,
        "sample01",
        {
            "assembly_bad[x]": "A" * 2700,
        },
    )

    genbank.run_genbank(
        config,
        sample,
    )

    out = sample / "genbank"

    fsa = fasta_ids(
        out / "submission.fsa"
    )

    tbl = [
        line.split(maxsplit=1)[1]
        for line in (
            out / "features.tbl"
        ).read_text().splitlines()
        if line.startswith(">Feature ")
    ]

    faa = [
        identifier.rsplit("_orf", 1)[0]
        for identifier in fasta_ids(
            out / "orfs.faa"
        )
    ]

    assert set(fsa) == set(tbl)

    assert set(fsa) == set(faa)


def test_genbank_feature_product_structure():

    orfs = [{
        "index": 1,
        "begin": 1,
        "end": 303,
        "strand": 1,
        "partial_begin": False,
        "partial_end": False,
        "product": "enzyme [family]\tvariant\ncontinued",
    }]

    table = genbank.feature_table(
        "sample01",
        orfs,
    )

    lines = table.splitlines()

    products = [
        line
        for line in lines
        if line.startswith("\t\t\tproduct\t")
    ]

    assert len(lines) == 5

    assert len(products) == 1

    assert products[0] == (
        "\t\t\tproduct\t"
        "enzyme [family] variant continued"
    )


def test_genbank_contamination_end_to_end(
    tmp_path,
    config,
):

    for name in (
        "sample01",
        "sample02",
    ):

        prepare_sample(
            tmp_path,
            name,
            {"contig_001": "A" * 2700},
        )

    diversity = (
        tmp_path / "cohort/diversity"
    )

    diversity.mkdir(
        parents=True,
    )

    (diversity / "contamination.tsv").write_text(
        "contig\tsample\tvotu\tcontig_depth\t"
        "votu_blank_depth\tdepth_ratio\tflag\n"
        "contig_001\tsample01\tvotu_001\t500\t10\t50\tok\n"
        "contig_001\tsample02\tvotu_001\t60\t10\t6\t"
        "possible_contamination\n"
    )

    results = {}

    for name in (
        "sample01",
        "sample02",
    ):

        sample = tmp_path / name

        genbank.run_genbank(
            config,
            sample,
        )

        results[name] = read_table(
            sample / "genbank/contigs.qc.tsv"
        )[0]

    assert (
        results["sample01"]["status"]
        == "submit"
    )

    assert (
        results["sample02"]["status"]
        == "review"
    )

    assert "possible_blank_contamination" not in (
        results["sample01"]["reasons"]
    )

    assert "possible_blank_contamination" in (
        results["sample02"]["reasons"]
    )
