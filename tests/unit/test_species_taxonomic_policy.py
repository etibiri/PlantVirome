"""Conservative Begomovirus taxonomic policy tests."""

from fractions import Fraction
from itertools import permutations

import pytest

from plantvirome.steps.species_science import (
    ReferenceEvidence,
    TaxonomicPolicy,
    assess_begomovirus,
    evidence_from_alignment,
    measure_alignment,
)


def evidence(
    reference="ref_1",
    species_id="11",
    species="Alpha virus",
    component="A",
    identity=Fraction(97, 100),
    query_cover=Fraction(1),
    reference_cover=Fraction(1),
):

    return ReferenceEvidence(
        reference=reference,
        species_id=species_id,
        species=species,
        component=component,
        identity=identity,
        query_cover=query_cover,
        reference_cover=reference_cover,
    )


def assess(
    rows,
    component="A",
    complete=True,
    structure=True,
):

    return assess_begomovirus(
        rows,
        query_component=component,
        complete_genome_candidate=complete,
        structure_resolved=structure,
    )


def test_no_reference():

    assert assess([]).call == "no_reference_match"


def test_known_species():

    result = assess([evidence()])

    assert result.call == "known_species"

    assert result.assigned_species_id == "11"

    assert result.assigned_species == "Alpha virus"

    assert result.best_references == ("ref_1",)


@pytest.mark.parametrize(
    "query_cover,reference_cover",
    [
        (Fraction(1), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1)),
        (Fraction(1, 2), Fraction(1, 2)),
    ],
)
def test_partial_related(query_cover, reference_cover):

    result = assess([
        evidence(
            identity=Fraction(1),
            query_cover=query_cover,
            reference_cover=reference_cover,
        )
    ])

    assert result.call == "partial_related"

    assert not result.assigned_species_id


def test_coverage_boundary():

    result = assess([
        evidence(
            query_cover=Fraction(80, 100),
            reference_cover=Fraction(80, 100),
        )
    ])

    assert result.call == "known_species"


def test_completeness_required():

    result = assess(
        [evidence()],
        complete=False,
    )

    assert result.call == "completeness_review"

    assert not result.assigned_species


def test_structure_required():

    result = assess(
        [evidence()],
        structure=False,
    )

    assert result.call == "structural_review"


def test_component_required():

    result = assess(
        [evidence()],
        component=None,
    )

    assert result.call == "component_review"


def test_other_component_no_species_assignment():

    result = assess(
        [
            evidence(
                component="B",
                identity=Fraction(99, 100),
            )
        ],
        component="B",
    )

    assert result.call == "other_component"

    assert not result.assigned_species_id

    assert not result.assigned_species

    assert result.best_identity == Fraction(
        99,
        100,
    )


def test_opposite_component_conflict():

    result = assess([
        evidence(),
        evidence(
            reference="ref_B",
            component="B",
            identity=Fraction(99, 100),
        ),
    ])

    assert result.call == "component_review"

    assert not result.assigned_species


def test_pending_identity():

    result = assess([
        evidence(
            identity=None,
            query_cover=None,
            reference_cover=None,
        )
    ])

    assert result.call == "pending_global_identity"


def test_unresolved_competing_reference():

    result = assess([
        evidence(),
        evidence(
            reference="ref_pending",
            species_id="21",
            species="Beta virus",
            identity=None,
            query_cover=None,
            reference_cover=None,
        ),
    ])

    assert result.call == (
        "reference_comparison_pending"
    )

    assert not result.assigned_species


@pytest.mark.parametrize(
    "identity,expected",
    [
        (Fraction(89, 100), "reference_panel_review"),
        (Fraction(90, 100), "reference_panel_review"),
        (Fraction(905, 1000), "borderline_review"),
        (Fraction(91, 100), "borderline_review"),
        (Fraction(915, 1000), "borderline_review"),
        (Fraction(92, 100), "known_species"),
        (Fraction(97, 100), "known_species"),
    ],
)
def test_exact_decision_boundaries(identity, expected):

    result = assess([
        evidence(identity=identity)
    ])

    assert result.call == expected


def test_species_ambiguity():

    result = assess([
        evidence(),
        evidence(
            reference="ref_2",
            species_id="21",
            species="Beta virus",
            identity=Fraction(93, 100),
        ),
    ])

    assert result.call == "ambiguous_species"

    assert result.qualifying_species_ids == (
        "11",
        "21",
    )

    assert not result.assigned_species


def test_same_species_multiple_references():

    result = assess([
        evidence(),
        evidence(
            reference="ref_2",
            identity=Fraction(96, 100),
        ),
    ])

    assert result.call == "known_species"

    assert result.qualifying_species_ids == ("11",)


def test_order_invariance():

    rows = [
        evidence(reference="ref_3"),
        evidence(reference="ref_1"),
        evidence(
            reference="ref_2",
            identity=Fraction(94, 100),
        ),
    ]

    expected = assess(rows)

    assert expected.best_references == (
        "ref_1",
        "ref_3",
    )

    for arrangement in permutations(rows):

        assert assess(list(arrangement)) == expected


def test_near_threshold_competitor_reported():

    result = assess([
        evidence(),
        evidence(
            reference="ref_2",
            species_id="21",
            species="Beta virus",
            identity=Fraction(905, 1000),
        ),
    ])

    assert result.call == "known_species"

    assert result.near_threshold_species_ids == (
        "21",
    )


@pytest.mark.parametrize(
    "species_id,species",
    [
        ("", "Alpha virus"),
        ("0", "Alpha virus"),
        ("11", ""),
    ],
)
def test_missing_metadata(species_id, species):

    result = assess([
        evidence(
            species_id=species_id,
            species=species,
        )
    ])

    assert result.call == (
        "reference_metadata_review"
    )


def test_conflicting_species_names():

    result = assess([
        evidence(),
        evidence(
            reference="ref_2",
            species_id="11",
            species="Conflicting species",
        ),
    ])

    assert result.call == (
        "reference_metadata_review"
    )


def test_conflicting_species_identifiers():

    result = assess([
        evidence(),
        evidence(
            reference="ref_2",
            species_id="21",
            species="Alpha virus",
        ),
    ])

    assert result.call == (
        "reference_metadata_review"
    )


def test_duplicate_reference_rejected():

    with pytest.raises(ValueError):

        assess([
            evidence(),
            evidence(),
        ])


def test_invalid_fraction_rejected():

    with pytest.raises(ValueError):

        evidence(identity=Fraction(101, 100))


def test_incomplete_measurements_rejected():

    with pytest.raises(ValueError):

        evidence(identity=None)


def test_float_threshold_rejected():

    with pytest.raises(TypeError):

        TaxonomicPolicy(
            species_threshold=0.91,
        )


def test_exact_alignment_evidence():

    metrics = measure_alignment(
        "ACGT----",
        "ACGTACGT",
        "ACGT",
        "ACGTACGT",
    )

    row = evidence_from_alignment(
        reference="ref_1",
        species_id="11",
        species="Alpha virus",
        component="A",
        metrics=metrics,
    )

    assert row.identity == Fraction(1)

    assert row.query_cover == Fraction(1)

    assert row.reference_cover == Fraction(1, 2)

    assert assess([row]).call == "partial_related"
