"""Independent scientific primitives for nucleotide species assessment.

These functions measure sequence evidence without assigning taxonomy.
Circular normalization does not establish biological genome completeness
or certify the biological origin of replication.
"""

from dataclasses import dataclass
from fractions import Fraction


DNA = frozenset("ACGT")

BEGOMOVIRUS_ORIGIN_MOTIF = "TAATATTAC"

_COMPLEMENT = str.maketrans(
    "ACGT",
    "TGCA",
)


class AlignmentIntegrityError(ValueError):
    """An alignment cannot be reconciled with its original sequences."""


@dataclass(frozen=True)
class CircularNormalization:
    """Result of exact motif-based circular normalization."""

    status: str
    sequence: str | None = None
    strand: str | None = None
    origin: int | None = None
    motif_hits: int = 0


def reverse_complement(sequence: str) -> str:
    """Reverse-complement an unambiguous DNA sequence."""

    sequence = sequence.upper()

    if not sequence or not set(sequence) <= DNA:
        raise ValueError("Expected nonempty unambiguous DNA")

    return sequence.translate(_COMPLEMENT)[::-1]


def rotate(sequence: str, offset: int) -> str:
    """Rotate a sequence by a zero-based offset."""

    if not sequence:
        raise ValueError("Cannot rotate an empty sequence")

    offset %= len(sequence)

    return sequence[offset:] + sequence[:offset]


def normalize_begomovirus(
    sequence: str,
) -> CircularNormalization:
    """Find a unique exact origin motif in either circular orientation.

    The normalized sequence starts at position 7 of TAATATTAC
    (zero-based), so AC is at the beginning and TAATATT at the end.

    A motif match alone is not evidence of physical circularity,
    genome completeness, component identity or species membership.
    """

    sequence = sequence.upper()

    motif = BEGOMOVIRUS_ORIGIN_MOTIF

    if not sequence:
        return CircularNormalization("EMPTY_SEQUENCE")

    if not set(sequence) <= DNA:
        return CircularNormalization(
            "AMBIGUOUS_NUCLEOTIDES"
        )

    if len(sequence) < len(motif):
        return CircularNormalization(
            "SEQUENCE_TOO_SHORT"
        )

    hits = []

    for strand, oriented in (
        ("+", sequence),
        ("-", reverse_complement(sequence)),
    ):

        circular = (
            oriented
            + oriented[:len(motif) - 1]
        )

        for position in range(len(oriented)):

            if circular.startswith(
                motif,
                position,
            ):

                origin = (
                    position + 7
                ) % len(oriented)

                hits.append((
                    strand,
                    origin,
                    rotate(oriented, origin),
                ))

    if not hits:
        return CircularNormalization(
            "MOTIF_NOT_FOUND"
        )

    if len(hits) != 1:
        return CircularNormalization(
            "AMBIGUOUS_MOTIF",
            motif_hits=len(hits),
        )

    strand, origin, normalized = hits[0]

    return CircularNormalization(
        status="MOTIF_NORMALIZED",
        sequence=normalized,
        strand=strand,
        origin=origin,
        motif_hits=1,
    )


def measure_alignment(
    aligned_query: str,
    aligned_reference: str,
    original_query: str,
    original_reference: str,
) -> dict:
    """Measure independently a validated pairwise alignment.

    Gap-deleted identity excludes columns containing a gap.
    Paired coverage measures the fraction of each original sequence
    represented in nucleotide-to-nucleotide alignment columns.
    """

    query = aligned_query.upper()

    reference = aligned_reference.upper()

    original_query = original_query.upper()

    original_reference = original_reference.upper()

    if not original_query or not original_reference:
        raise AlignmentIntegrityError(
            "Empty original sequence"
        )

    if (
        not set(original_query) <= DNA
        or not set(original_reference) <= DNA
    ):
        raise AlignmentIntegrityError(
            "Ambiguous or unsupported nucleotide"
        )

    if len(query) != len(reference):
        raise AlignmentIntegrityError(
            "Alignment length mismatch"
        )

    allowed = DNA | {"-"}

    if (
        not set(query) <= allowed
        or not set(reference) <= allowed
    ):
        raise AlignmentIntegrityError(
            "Unsupported alignment symbol"
        )

    if query.replace("-", "") != original_query:
        raise AlignmentIntegrityError(
            "Query sequence integrity failure"
        )

    if reference.replace("-", "") != original_reference:
        raise AlignmentIntegrityError(
            "Reference sequence integrity failure"
        )

    matches = 0

    substitutions = 0

    query_gaps = 0

    reference_gaps = 0

    for q, r in zip(query, reference):

        if q == "-" and r == "-":
            raise AlignmentIntegrityError(
                "Double-gap column"
            )

        if q == "-":
            query_gaps += 1

        elif r == "-":
            reference_gaps += 1

        elif q == r:
            matches += 1

        else:
            substitutions += 1

    comparable = matches + substitutions

    if not comparable:
        raise AlignmentIntegrityError(
            "No comparable nucleotide positions"
        )

    gaps = query_gaps + reference_gaps

    return {
        "query_length": len(original_query),
        "reference_length": len(original_reference),
        "alignment_columns": len(query),
        "matches": matches,
        "substitutions": substitutions,
        "gap_columns": gaps,
        "query_gap_columns": query_gaps,
        "reference_gap_columns": reference_gaps,
        "comparable_columns": comparable,
        "identity_gap_deleted": matches / comparable,
        "identity_gap_included": matches / len(query),
        "query_cover": comparable / len(original_query),
        "reference_cover": comparable / len(original_reference),
        "metric": "pairwise_gap_deleted",
    }


def exact_identity(metrics: dict) -> Fraction:
    """Return the exact gap-deleted identity for threshold evaluation."""

    matches = metrics["matches"]

    comparable = metrics["comparable_columns"]

    if (
        type(matches) is not int
        or type(comparable) is not int
        or not 0 <= matches <= comparable
        or comparable == 0
    ):
        raise AlignmentIntegrityError(
            "Invalid identity counts"
        )

    return Fraction(
        matches,
        comparable,
    )


@dataclass(frozen=True)
class TaxonomicPolicy:
    """Explicit operational policy for Begomovirus DNA-A assessment."""

    species_threshold: Fraction = Fraction(91, 100)
    borderline_margin: Fraction = Fraction(1, 100)
    min_query_cover: Fraction = Fraction(80, 100)
    min_reference_cover: Fraction = Fraction(80, 100)

    def __post_init__(self):

        for name in (
            "species_threshold",
            "borderline_margin",
            "min_query_cover",
            "min_reference_cover",
        ):

            value = getattr(self, name)

            if not isinstance(value, Fraction):
                raise TypeError(
                    f"{name} must be a Fraction"
                )

            if not 0 <= value <= 1:
                raise ValueError(
                    f"Invalid policy value: {name}"
                )


BEGOMOVIRUS_DNA_A_POLICY = TaxonomicPolicy()


@dataclass(frozen=True)
class ReferenceEvidence:
    """Evidence for a single query-reference comparison.

    Missing global measurements represent an unresolved comparison.
    Species identifiers must refer to species-level taxonomy in the
    taxonomy namespace used by the reference panel.
    """

    reference: str
    species_id: str
    species: str
    component: str
    identity: Fraction | None
    query_cover: Fraction | None
    reference_cover: Fraction | None

    def __post_init__(self):

        if not self.reference.strip():
            raise ValueError("Empty reference identifier")

        if self.component not in ("A", "B"):
            raise ValueError(
                "Unsupported reference component"
            )

        measurements = (
            self.identity,
            self.query_cover,
            self.reference_cover,
        )

        if all(value is None for value in measurements):
            return

        if any(value is None for value in measurements):
            raise ValueError(
                "Incomplete global measurements"
            )

        for value in measurements:

            if not isinstance(value, Fraction):
                raise TypeError(
                    "Measurements must be exact Fractions"
                )

            if not 0 <= value <= 1:
                raise ValueError(
                    "Measurement outside [0, 1]"
                )


@dataclass(frozen=True)
class TaxonomicAssessment:
    """Scientific decision, separate from the nearest-reference evidence."""

    call: str

    assigned_species_id: str = ""
    assigned_species: str = ""

    best_references: tuple[str, ...] = ()
    best_identity: Fraction | None = None

    qualifying_species_ids: tuple[str, ...] = ()

    near_threshold_species_ids: tuple[str, ...] = ()


def evidence_from_alignment(
    *,
    reference: str,
    species_id: str,
    species: str,
    component: str,
    metrics: dict,
) -> ReferenceEvidence:
    """Construct exact evidence from validated alignment measurements."""

    comparable = metrics["comparable_columns"]

    query_length = metrics["query_length"]

    reference_length = metrics["reference_length"]

    if (
        type(query_length) is not int
        or type(reference_length) is not int
        or query_length <= 0
        or reference_length <= 0
        or comparable > query_length
        or comparable > reference_length
    ):
        raise AlignmentIntegrityError(
            "Invalid coverage counts"
        )

    return ReferenceEvidence(
        reference=reference,
        species_id=species_id,
        species=species,
        component=component,
        identity=exact_identity(metrics),
        query_cover=Fraction(
            comparable,
            query_length,
        ),
        reference_cover=Fraction(
            comparable,
            reference_length,
        ),
    )


def assess_begomovirus(
    comparisons: list[ReferenceEvidence],
    *,
    query_component: str | None,
    complete_genome_candidate: bool,
    structure_resolved: bool,
    policy: TaxonomicPolicy = BEGOMOVIRUS_DNA_A_POLICY,
) -> TaxonomicAssessment:
    """Evaluate a Begomovirus query conservatively.

    The component, structural assessment and completeness evidence
    must be provided independently by the caller.

    The function does not infer genome completeness from coverage,
    identify species from DNA-B, declare strains, or declare novelty.
    """

    if query_component not in (None, "A", "B"):
        raise ValueError(
            "Unsupported query component"
        )

    if type(complete_genome_candidate) is not bool:
        raise TypeError(
            "Completeness evidence must be Boolean"
        )

    if type(structure_resolved) is not bool:
        raise TypeError(
            "Structural evidence must be Boolean"
        )

    identifiers = [
        row.reference
        for row in comparisons
    ]

    if len(identifiers) != len(set(identifiers)):
        raise ValueError(
            "Duplicate reference evidence"
        )

    if not comparisons:
        return TaxonomicAssessment(
            "no_reference_match"
        )

    if not structure_resolved:
        return TaxonomicAssessment(
            "structural_review"
        )

    if query_component is None:
        return TaxonomicAssessment(
            "component_review"
        )

    relevant = [
        row
        for row in comparisons
        if row.component == query_component
    ]

    if not relevant:
        return TaxonomicAssessment(
            "component_review"
        )

    measured = [
        row
        for row in relevant
        if row.identity is not None
    ]

    if not measured:
        return TaxonomicAssessment(
            "pending_global_identity"
        )

    eligible = [
        row
        for row in measured
        if row.query_cover >= policy.min_query_cover
        and row.reference_cover >= policy.min_reference_cover
    ]

    pool = eligible or measured

    best_identity = max(
        row.identity
        for row in pool
    )

    best_references = tuple(sorted(
        row.reference
        for row in pool
        if row.identity == best_identity
    ))

    def decision(
        call,
        assigned_id="",
        assigned_name="",
        qualifying=(),
        near_threshold=(),
    ):

        return TaxonomicAssessment(
            call=call,
            assigned_species_id=assigned_id,
            assigned_species=assigned_name,
            best_references=best_references,
            best_identity=best_identity,
            qualifying_species_ids=tuple(
                sorted(qualifying)
            ),
            near_threshold_species_ids=tuple(
                sorted(near_threshold)
            ),
        )

    if len(measured) != len(relevant):
        return decision(
            "reference_comparison_pending"
        )

    if not eligible:
        return decision(
            "partial_related"
        )

    opposite = [
        row
        for row in comparisons
        if row.component != query_component
        and row.identity is not None
        and row.query_cover >= policy.min_query_cover
        and row.reference_cover >= policy.min_reference_cover
    ]

    if opposite and max(
        row.identity
        for row in opposite
    ) >= best_identity:

        return decision(
            "component_review"
        )

    if not complete_genome_candidate:
        return decision(
            "completeness_review"
        )

    if query_component == "B":
        return decision(
            "other_component"
        )

    # Validate the taxonomic metadata before species-level decisions.

    names_by_id = {}

    ids_by_name = {}

    for row in eligible:

        if (
            not row.species_id.strip()
            or not row.species.strip()
            or row.species_id.strip() == "0"
        ):
            return decision(
                "reference_metadata_review"
            )

        previous_name = names_by_id.get(
            row.species_id
        )

        if (
            previous_name is not None
            and previous_name != row.species
        ):
            return decision(
                "reference_metadata_review"
            )

        previous_id = ids_by_name.get(
            row.species
        )

        if (
            previous_id is not None
            and previous_id != row.species_id
        ):
            return decision(
                "reference_metadata_review"
            )

        names_by_id[row.species_id] = row.species

        ids_by_name[row.species] = row.species_id

    qualifying = {
        row.species_id
        for row in eligible
        if row.identity >= policy.species_threshold
    }

    near_threshold = {
        row.species_id
        for row in eligible
        if row.identity < policy.species_threshold
        and (
            policy.species_threshold - row.identity
            < policy.borderline_margin
        )
    }

    if len(qualifying) > 1:

        return decision(
            "ambiguous_species",
            qualifying=qualifying,
            near_threshold=near_threshold,
        )

    if abs(
        best_identity - policy.species_threshold
    ) < policy.borderline_margin:

        return decision(
            "borderline_review",
            qualifying=qualifying,
            near_threshold=near_threshold,
        )

    if not qualifying:

        return decision(
            "reference_panel_review",
            near_threshold=near_threshold,
        )

    assigned = next(iter(qualifying))

    return decision(
        "known_species",
        assigned_id=assigned,
        assigned_name=names_by_id[assigned],
        qualifying=qualifying,
        near_threshold=near_threshold,
    )
