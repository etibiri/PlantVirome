"""Operational tests for the global Begomovirus alignment engine."""

import random
import shutil

from fractions import Fraction

import pytest

from plantvirome.steps.species_global import (
    SpeciesEvidenceError,
    compare_global,
    load_global_references,
    parse_prescreen_paf,
    read_strict_fasta,
)

from plantvirome.steps.species_science import (
    normalize_begomovirus,
    reverse_complement,
    rotate,
)


def biological_like_sequence(seed=17):

    rng = random.Random(seed)

    sequence = (
        "TAATATTAC"
        + "".join(
            rng.choices("ACGT", k=2790)
        )
        + "A"
    )

    assert len(sequence) == 2800

    assert (
        normalize_begomovirus(sequence).status
        == "MOTIF_NORMALIZED"
    )

    return sequence


def test_read_strict_fasta(tmp_path):

    path = tmp_path / "reference.fasta"

    path.write_text(
        ">ref1\nACGT\nACGT\n"
        ">ref2\nTTTT\n"
    )

    assert read_strict_fasta(path) == {
        "ref1": "ACGTACGT",
        "ref2": "TTTT",
    }


@pytest.mark.parametrize(
    "content",
    [
        ">ref1\nACGT\n>ref1\nACGT\n",
        "ACGT\n>ref1\nACGT\n",
        ">ref1\n",
        ">ref 1\nACGT\n",
        ">ref1\nAC GT\n",
    ],
)
def test_invalid_fasta_rejected(tmp_path, content):

    path = tmp_path / "invalid.fasta"

    path.write_text(content)

    with pytest.raises(SpeciesEvidenceError):

        read_strict_fasta(path)


def test_reference_metadata(tmp_path):

    path = tmp_path / "references.fasta"

    sequence = biological_like_sequence()

    path.write_text(
        f">R1.1|Alpha_virus|11|A\n{sequence}\n"
    )

    references = load_global_references(path)

    assert len(references) == 1

    assert references[0].accession == "R1.1"

    assert references[0].species == "Alpha virus"

    assert references[0].species_id == "11"

    assert references[0].component == "A"

    assert references[0].sequence.startswith("AC")


@pytest.mark.parametrize(
    "header",
    [
        "ref1",
        "ref1|Alpha_virus|11|unknown",
        "ref1||11|A",
        "ref1|Alpha_virus|0|A",
    ],
)
def test_invalid_reference_metadata(tmp_path, header):

    path = tmp_path / "references.fasta"

    path.write_text(
        f">{header}\n{biological_like_sequence()}\n"
    )

    with pytest.raises(SpeciesEvidenceError):

        load_global_references(path)


def test_reference_without_motif_rejected(tmp_path):

    path = tmp_path / "references.fasta"

    path.write_text(
        ">R1.1|Alpha_virus|11|A\n"
        + "GCGC" * 700
        + "\n"
    )

    with pytest.raises(SpeciesEvidenceError):

        load_global_references(path)


def test_duplicate_reference_accession(tmp_path):

    path = tmp_path / "references.fasta"

    sequence = biological_like_sequence()

    path.write_text(
        f">R1.1|Alpha_virus|11|A\n{sequence}\n"
        f">R1.1|Beta_virus|21|B\n{sequence}\n"
    )

    with pytest.raises(SpeciesEvidenceError):

        load_global_references(path)


def test_prescreen_dual_origin_records(tmp_path):

    path = tmp_path / "query.paf"

    path.write_text(
        "normalized\t100\t0\t100\t+\t"
        "r000001\t100\t0\t100\t100\t100\t60\n"
        "rotated_half\t100\t0\t50\t+\t"
        "r000001\t100\t50\t100\t50\t50\t60\n"
        "rotated_half\t100\t0\t50\t+\t"
        "r000002\t100\t0\t50\t48\t50\t30\n"
    )

    segments = parse_prescreen_paf(
        path,
        {
            "normalized": 100,
            "rotated_half": 100,
        },
        {
            "r000001": 100,
            "r000002": 100,
        },
    )

    assert len(segments) == 3

    assert {
        segment.target_id
        for segment in segments
    } == {
        "r000001",
        "r000002",
    }


@pytest.mark.parametrize(
    "line",
    [
        "unknown\t100\t0\t100\t+\tr1\t100\t0\t100\t100\t100\t60",
        "q1\t100\t0\t100\t+\tunknown\t100\t0\t100\t100\t100\t60",
        "q1\t99\t0\t99\t+\tr1\t100\t0\t100\t99\t100\t60",
        "q1\t100\t0\t101\t+\tr1\t100\t0\t100\t100\t100\t60",
        "q1\t100\t0\t100\tX\tr1\t100\t0\t100\t100\t100\t60",
        "q1\t100\t0\t100\t+\tr1\t100\t0\t100\t101\t100\t60",
        "q1\t100\t0\t100\t+\tr1\t100\t0\t100\t100\t100\t256",
        "q1\t100",
    ],
)
def test_invalid_prescreen_paf(tmp_path, line):

    path = tmp_path / "invalid.paf"

    path.write_text(
        line + "\n"
    )

    with pytest.raises(SpeciesEvidenceError):

        parse_prescreen_paf(
            path,
            {"q1": 100},
            {"r1": 100},
        )


def test_unresolved_query_without_tool_execution(tmp_path):

    path = tmp_path / "references.fasta"

    path.write_text(
        ">R1.1|Alpha_virus|11|A\n"
        + biological_like_sequence()
        + "\n"
    )

    references = load_global_references(path)

    work = tmp_path / "work"

    result = compare_global(
        "GCGC" * 700,
        references,
        work,
        1,
    )

    assert result.normalization.status == "MOTIF_NOT_FOUND"

    assert not result.candidates

    assert not list(work.iterdir())


@pytest.mark.skipif(
    not shutil.which("minimap2")
    or not shutil.which("mafft"),
    reason="Minimap2 and MAFFT required",
)
def test_real_dual_origin_global_comparison(tmp_path):

    sequence = biological_like_sequence()

    path = tmp_path / "references.fasta"

    path.write_text(
        f">R1.1|Alpha_virus|11|A\n{sequence}\n"
    )

    references = load_global_references(path)

    outcomes = []

    for index, query in enumerate((
        sequence,
        rotate(sequence, 701),
        reverse_complement(
            rotate(sequence, 701)
        ),
    )):

        work = tmp_path / f"work_{index}"

        result = compare_global(
            query,
            references,
            work,
            2,
        )

        assert len(result.candidates) == 1

        candidate = result.candidates[0]

        assert candidate.evidence.reference == "R1.1"

        assert candidate.evidence.identity == Fraction(1)

        assert candidate.evidence.query_cover == Fraction(1)

        assert candidate.evidence.reference_cover == Fraction(1)

        assert (
            result.normalization.sequence
            == references[0].sequence
        )

        assert len(list(
            work.glob("*.aligned.fasta")
        )) == 1

        outcomes.append(
            candidate.evidence
        )

    assert outcomes[0] == outcomes[1] == outcomes[2]


@pytest.mark.parametrize(
    "qspan,tspan,matches,block",
    [
        (10, 10, 100, 100),  # Original regression
        (10, 20, 11, 19),    # Query span exceeded
        (20, 10, 11, 19),    # Target span exceeded
        (10, 10, 9, 12),     # Too many columns for nine matches
    ],
)
def test_paf_impossible_counts(tmp_path, qspan, tspan, matches, block):
    path = tmp_path / "invalid.paf"
    path.write_text(
        "q\t200\t0\t10\t+\tr\t200\t0\t10\t10\t10\t60\n"
        f"q\t200\t7\t{7 + qspan}\t-\tr\t200\t3\t{3 + tspan}\t"
        f"{matches}\t{block}\t60\n"
    )
    with pytest.raises(SpeciesEvidenceError, match=r"invalid\.paf:2"):
        parse_prescreen_paf(path, {"q": 200}, {"r": 200})


@pytest.mark.parametrize("strand", ["+", "-"])
def test_paf_unequal_spans_at_bound(tmp_path, strand):
    path = tmp_path / "valid.paf"
    path.write_text(
        f"q\t100\t7\t17\t{strand}\tr\t100\t3\t15\t10\t12\t255\tNM:i:2\n"
    )
    (segment,) = parse_prescreen_paf(path, {"q": 100}, {"r": 100})
    assert (segment.matches, segment.block, segment.strand) == (10, 12, strand)
