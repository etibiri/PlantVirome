"""Scientific regression tests for collaborative Diversity fixes."""

import csv
import random
import shutil

import pytest

from plantvirome.config import Config

from plantvirome.steps.diversity import run_diversity


pytestmark = pytest.mark.skipif(
    not shutil.which("minimap2"),
    reason="minimap2 is required",
)


def random_sequence(seed, length=2700):

    rng = random.Random(seed)

    return "".join(
        rng.choices("ACGT", k=length)
    )


def read_table(path):

    with path.open() as handle:

        return list(
            csv.DictReader(
                handle,
                delimiter="\t",
            )
        )


def make_sample(
    root,
    sample,
    contig,
    sequence,
    depth,
    taxon="Synthetic virus",
):

    base = root / sample

    for step in (
        "assemble",
        "abundance",
        "classify",
    ):

        (base / step).mkdir(
            parents=True,
            exist_ok=True,
        )

    (base / "assemble/contigs.fasta").write_text(
        f">{contig}\n{sequence}\n"
    )

    (base / "abundance/.done").touch()

    (base / "abundance/abundance.tsv").write_text(
        "contig\tlength\treads\tmean_depth\tdepth_cv\t"
        "breadth\tdetected\trel_abundance\tchimeric_reads\n"
        f"{contig}\t{len(sequence)}\t10\t{depth}\t"
        "0.1\t1\tTrue\t0.5\t0\n"
    )

    (base / "classify/taxonomy.tsv").write_text(
        "contig\tname\ttier\tlineage\n"
        f"{contig}\t{taxon}\tclose\tViruses;{taxon}\n"
    )


def execute(root, samples=None, blanks=None):

    cfg = Config.model_validate({
        "diversity": {
            "exclude_unclassified": False,
            "blanks": blanks or [],
            "blank_ratio": 10,
        }
    })

    run_diversity(
        cfg,
        root,
        samples,
        2,
    )

    return root / "cohort/diversity"


def test_cross_sample_contig_isolation(tmp_path):

    make_sample(
        tmp_path,
        "sample01",
        "contig_001",
        random_sequence(1),
        120,
        "Alpha virus",
    )

    make_sample(
        tmp_path,
        "sample02",
        "contig_001",
        random_sequence(2),
        80,
        "Beta virus",
    )

    out = execute(tmp_path)

    memberships = read_table(
        out / "votus.tsv"
    )

    assert len(memberships) == 2

    assignment = {
        (r["sample"], r["contig"]): r["votu"]
        for r in memberships
    }

    assert set(assignment) == {
        ("sample01", "contig_001"),
        ("sample02", "contig_001"),
    }

    assert len(set(assignment.values())) == 2

    table = {
        r["votu"]: r
        for r in read_table(
            out / "votu_table.tsv"
        )
    }

    alpha = table[
        assignment[("sample01", "contig_001")]
    ]

    beta = table[
        assignment[("sample02", "contig_001")]
    ]

    assert alpha["taxon"] == "Alpha virus"

    assert beta["taxon"] == "Beta virus"

    assert float(alpha["sample01"]) == 120

    assert float(alpha["sample02"]) == 0

    assert float(beta["sample01"]) == 0

    assert float(beta["sample02"]) == 80


def test_internal_identifier_collision(tmp_path):

    make_sample(
        tmp_path,
        "sample__A",
        "contig1",
        random_sequence(3),
        100,
    )

    make_sample(
        tmp_path,
        "sample",
        "A__contig1",
        random_sequence(4),
        200,
    )

    out = execute(tmp_path)

    memberships = read_table(
        out / "votus.tsv"
    )

    assert len(memberships) == 2

    assert {
        (r["sample"], r["contig"])
        for r in memberships
    } == {
        ("sample__A", "contig1"),
        ("sample", "A__contig1"),
    }

    assert len({
        r["votu"]
        for r in memberships
    }) == 2


def test_shared_genome_and_blank_contamination(tmp_path):

    sequence = random_sequence(5)

    for sample, depth in (
        ("sample01", 500),
        ("sample02", 60),
        ("blank", 10),
    ):

        make_sample(
            tmp_path,
            sample,
            "contig_001",
            sequence,
            depth,
        )

    out = execute(
        tmp_path,
        blanks=["blank"],
    )

    memberships = read_table(
        out / "votus.tsv"
    )

    assert len(memberships) == 3

    assert len({
        r["votu"]
        for r in memberships
    }) == 1

    flags = {
        (r["sample"], r["contig"]): r
        for r in read_table(
            out / "contamination.tsv"
        )
    }

    assert set(flags) == {
        ("sample01", "contig_001"),
        ("sample02", "contig_001"),
    }

    assert (
        flags[
            ("sample01", "contig_001")
        ]["flag"]
        == "ok"
    )

    assert (
        flags[
            ("sample02", "contig_001")
        ]["flag"]
        == "possible_contamination"
    )

    assert float(
        flags[
            ("sample01", "contig_001")
        ]["depth_ratio"]
    ) == 50.0

    assert float(
        flags[
            ("sample02", "contig_001")
        ]["depth_ratio"]
    ) == 6.0


def test_representative_order_independence(tmp_path):

    sequence = random_sequence(6)

    outputs = []

    for index, order in enumerate((
        ["sample01", "sample02"],
        ["sample02", "sample01"],
    )):

        root = tmp_path / f"cohort_{index}"

        root.mkdir()

        make_sample(
            root,
            "sample01",
            "contig_001",
            sequence,
            100,
            "Alpha virus",
        )

        make_sample(
            root,
            "sample02",
            "contig_001",
            sequence,
            100,
            "Beta virus",
        )

        out = execute(
            root,
            samples=order,
        )

        result = read_table(
            out / "votu_table.tsv"
        )

        assert len(result) == 1

        outputs.append(
            result[0]["taxon"]
        )

    assert outputs == [
        "Alpha virus",
        "Alpha virus",
    ]


def test_genbank_sample_specific_contamination(tmp_path):

    from plantvirome.steps.genbank import (
        _sample_contamination,
    )

    path = tmp_path / "contamination.tsv"

    path.write_text(
        "contig\tsample\tvotu\tcontig_depth\t"
        "votu_blank_depth\tdepth_ratio\tflag\n"
        "contig_001\tsample01\tvotu_001\t500\t10\t50\tok\n"
        "contig_001\tsample02\tvotu_001\t60\t10\t6\t"
        "possible_contamination\n"
    )

    first = _sample_contamination(
        path,
        "sample01",
    )

    second = _sample_contamination(
        path,
        "sample02",
    )

    assert first["contig_001"]["flag"] == "ok"

    assert (
        second["contig_001"]["flag"]
        == "possible_contamination"
    )

    assert _sample_contamination(
        path,
        "unknown_sample",
    ) == {}

    assert _sample_contamination(
        tmp_path / "missing.tsv",
        "sample01",
    ) == {}
