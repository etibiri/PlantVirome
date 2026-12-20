"""Tests for independent scientific primitives used by Species."""

from fractions import Fraction

import pytest

from plantvirome.steps.species_science import (
    AlignmentIntegrityError,
    exact_identity,
    measure_alignment,
    normalize_begomovirus,
    reverse_complement,
    rotate,
)


@pytest.mark.parametrize(
    "query,reference,matches,substitutions,gaps",
    [
        ("ACGT", "ACGT", 4, 0, 0),
        ("ACGT", "ACGA", 3, 1, 0),
        ("ACGTT", "ACG-T", 4, 0, 1),
        ("ACG-T", "ACGTT", 4, 0, 1),
        ("ACGT----", "ACGTACGT", 4, 0, 4),
        ("AAAA", "TTTT", 0, 4, 0),
    ],
)
def test_alignment_metrics(
    query,
    reference,
    matches,
    substitutions,
    gaps,
):

    metrics = measure_alignment(
        query,
        reference,
        query.replace("-", ""),
        reference.replace("-", ""),
    )

    assert metrics["matches"] == matches

    assert metrics["substitutions"] == substitutions

    assert metrics["gap_columns"] == gaps

    assert exact_identity(metrics) == Fraction(
        matches,
        matches + substitutions,
    )


def test_asymmetric_coverage():

    metrics = measure_alignment(
        "ACGT----",
        "ACGTACGT",
        "ACGT",
        "ACGTACGT",
    )

    assert metrics["identity_gap_deleted"] == 1.0

    assert metrics["identity_gap_included"] == 0.5

    assert metrics["query_cover"] == 1.0

    assert metrics["reference_cover"] == 0.5


@pytest.mark.parametrize(
    "query,reference,original_q,original_r",
    [
        ("ACGT", "ACG", "ACGT", "ACG"),
        ("ACGT", "ACGT", "ACGA", "ACGT"),
        ("ACGT", "ACGT", "ACGT", "ACGA"),
        ("AC-GT", "AC-GT", "ACGT", "ACGT"),
        ("ACNT", "ACGT", "ACNT", "ACGT"),
        ("ACGT", "----", "ACGT", ""),
        ("ACGT----", "----ACGT", "ACGT", "ACGT"),
    ],
)
def test_invalid_alignment(
    query,
    reference,
    original_q,
    original_r,
):

    with pytest.raises(AlignmentIntegrityError):

        measure_alignment(
            query,
            reference,
            original_q,
            original_r,
        )


def test_exact_threshold_arithmetic():

    assert exact_identity({
        "matches": 91,
        "comparable_columns": 100,
    }) == Fraction(91, 100)

    assert exact_identity({
        "matches": 2543,
        "comparable_columns": 2795,
    }) < Fraction(91, 100)


@pytest.mark.parametrize(
    "matches,comparable",
    [
        (-1, 10),
        (11, 10),
        (0, 0),
        (1.0, 2),
        (True, 2),
    ],
)
def test_invalid_identity_counts(
    matches,
    comparable,
):

    with pytest.raises(AlignmentIntegrityError):

        exact_identity({
            "matches": matches,
            "comparable_columns": comparable,
        })


def test_circular_normalization_all_rotations():

    original = (
        "TAATATTAC"
        + "GCGCGTCCGAGGCCGTCGCA"
    )

    expected = normalize_begomovirus(original)

    assert expected.status == "MOTIF_NORMALIZED"

    assert expected.sequence.startswith("AC")

    assert expected.sequence.endswith("TAATATT")

    assert expected.motif_hits == 1

    for offset in range(len(original)):

        rotated = rotate(original, offset)

        for sequence in (
            rotated,
            reverse_complement(rotated),
        ):

            result = normalize_begomovirus(sequence)

            assert result.status == "MOTIF_NORMALIZED"

            assert result.sequence == expected.sequence

            assert result.strand in ("+", "-")

            assert 0 <= result.origin < len(sequence)

            oriented = (
                sequence
                if result.strand == "+"
                else reverse_complement(sequence)
            )

            assert rotate(
                oriented,
                result.origin,
            ) == result.sequence


@pytest.mark.parametrize(
    "sequence,status",
    [
        ("", "EMPTY_SEQUENCE"),
        ("ACGT", "SEQUENCE_TOO_SHORT"),
        ("ACGTNACGTACGT", "AMBIGUOUS_NUCLEOTIDES"),
        ("GCGCGCGCGCGCGCGC", "MOTIF_NOT_FOUND"),
        (
            "TAATATTACGCGC" * 2,
            "AMBIGUOUS_MOTIF",
        ),
    ],
)
def test_unresolved_normalization(
    sequence,
    status,
):

    result = normalize_begomovirus(sequence)

    assert result.status == status

    assert result.sequence is None

    assert result.strand is None

    assert result.origin is None


def test_reverse_complement_validation():

    assert reverse_complement("AACG") == "CGTT"

    with pytest.raises(ValueError):

        reverse_complement("AACN")


def test_empty_rotation():

    with pytest.raises(ValueError):

        rotate("", 0)



def test_opposite_strand_motif_ambiguity():
    """A circular G|TAATATTAC junction supports both orientations."""

    original = (
        "TAATATTAC"
        + "GCGCGTCCGAGGCCGTCGCG"
    )

    for offset in range(len(original)):

        rotated = rotate(original, offset)

        for sequence in (
            rotated,
            reverse_complement(rotated),
        ):

            result = normalize_begomovirus(sequence)

            assert result.status == "AMBIGUOUS_MOTIF"

            assert result.motif_hits == 2

            assert result.sequence is None

            assert result.strand is None

            assert result.origin is None
