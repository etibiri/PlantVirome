"""Operational global-alignment engine for circular Begomovirus genomes.

This module performs reference validation, dual-origin Minimap2
prescreening and pairwise global alignment.

It produces scientific evidence without establishing genome
completeness, structural integrity or species membership.
"""

from dataclasses import dataclass
from pathlib import Path

from ..publication import run_atomic, staged_directory

from .species_science import (
    CircularNormalization,
    ReferenceEvidence,
    evidence_from_alignment,
    measure_alignment,
    normalize_begomovirus,
    rotate,
)


class SpeciesEvidenceError(ValueError):
    """Invalid reference, alignment or candidate evidence."""


@dataclass(frozen=True)
class ReferenceGenome:
    """A normalized and metadata-labelled reference genome."""

    accession: str
    species_id: str
    species: str
    component: str
    normalization: CircularNormalization

    @property
    def sequence(self) -> str:

        if self.normalization.sequence is None:
            raise SpeciesEvidenceError(
                f"Unresolved reference: {self.accession}"
            )

        return self.normalization.sequence


@dataclass(frozen=True)
class PafSegment:
    """Validated alignment coordinates from a prescreen representation."""

    query_id: str
    target_id: str

    query_length: int
    query_start: int
    query_end: int

    strand: str

    target_length: int
    target_start: int
    target_end: int

    matches: int
    block: int
    mapq: int


@dataclass(frozen=True)
class CandidateComparison:
    """Global scientific evidence and its prescreen segments."""

    evidence: ReferenceEvidence
    prescreen_segments: tuple[PafSegment, ...]


@dataclass(frozen=True)
class GlobalComparisons:
    """Result for one contig, before taxonomic decision."""

    normalization: CircularNormalization

    candidates: tuple[CandidateComparison, ...] = ()

    normalized_candidate_count: int = 0

    half_rotated_candidate_count: int = 0


def read_strict_fasta(
    path: Path,
) -> dict[str, str]:
    """Read FASTA records without silently replacing duplicate IDs."""

    records = {}

    current = None

    with path.open() as handle:

        for number, raw in enumerate(handle, 1):

            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):

                current = line[1:].strip()

                if (
                    not current
                    or any(
                        char.isspace()
                        for char in current
                    )
                ):
                    raise SpeciesEvidenceError(
                        f"Invalid FASTA identifier at {path}:{number}"
                    )

                if current in records:
                    raise SpeciesEvidenceError(
                        f"Duplicate FASTA identifier: {current}"
                    )

                records[current] = []

            else:

                if current is None:
                    raise SpeciesEvidenceError(
                        f"Sequence before FASTA header: {path}:{number}"
                    )

                if any(
                    char.isspace()
                    for char in line
                ):
                    raise SpeciesEvidenceError(
                        f"Whitespace inside FASTA sequence: {path}:{number}"
                    )

                records[current].append(
                    line.upper()
                )

    result = {
        key: "".join(parts)
        for key, parts in records.items()
    }

    for key, sequence in result.items():

        if not sequence:
            raise SpeciesEvidenceError(
                f"Empty FASTA record: {key}"
            )

    return result


def load_global_references(
    path: Path,
) -> tuple[ReferenceGenome, ...]:
    """Load strict Begomovirus A/B references.

    Expected header:
        accession|species_name|species_id|A_or_B

    Unresolvable references are rejected rather than silently omitted.
    This strict profile requires curated reference metadata.
    """

    sequences = read_strict_fasta(path)

    if not sequences:
        raise SpeciesEvidenceError(
            "Empty reference panel"
        )

    references = []

    accessions = set()

    for header, sequence in sequences.items():

        parts = header.split("|")

        if len(parts) != 4:
            raise SpeciesEvidenceError(
                f"Invalid reference header: {header}"
            )

        accession, species, species_id, component = parts

        if not accession:
            raise SpeciesEvidenceError(
                "Empty reference accession"
            )

        if accession in accessions:
            raise SpeciesEvidenceError(
                f"Duplicate reference accession: {accession}"
            )

        if component not in ("A", "B"):
            raise SpeciesEvidenceError(
                f"Unsupported component: {component}"
            )

        if (
            not species
            or not species_id
            or species_id == "0"
        ):
            raise SpeciesEvidenceError(
                f"Missing reference taxonomy: {accession}"
            )

        normalized = normalize_begomovirus(
            sequence
        )

        if normalized.status != "MOTIF_NORMALIZED":
            raise SpeciesEvidenceError(
                f"Reference {accession}: {normalized.status}"
            )

        accessions.add(accession)

        references.append(
            ReferenceGenome(
                accession=accession,
                species_id=species_id,
                species=species.replace("_", " "),
                component=component,
                normalization=normalized,
            )
        )

    return tuple(sorted(
        references,
        key=lambda ref: ref.accession,
    ))


def parse_prescreen_paf(
    path: Path,
    query_lengths: dict[str, int],
    target_lengths: dict[str, int],
) -> tuple[PafSegment, ...]:
    """Validate the mandatory PAF fields and sequence associations."""

    segments = []

    with path.open() as handle:

        for number, raw in enumerate(handle, 1):

            columns = raw.rstrip("\n").split("\t")

            if len(columns) < 12:
                raise SpeciesEvidenceError(
                    f"Malformed PAF record: {path}:{number}"
                )

            query = columns[0]

            target = columns[5]

            if query not in query_lengths:
                raise SpeciesEvidenceError(
                    f"Unexpected PAF query: {query}"
                )

            if target not in target_lengths:
                raise SpeciesEvidenceError(
                    f"Unexpected PAF target: {target}"
                )

            try:

                qlen = int(columns[1])

                qs = int(columns[2])

                qe = int(columns[3])

                strand = columns[4]

                tlen = int(columns[6])

                ts = int(columns[7])

                te = int(columns[8])

                matches = int(columns[9])

                block = int(columns[10])

                mapq = int(columns[11])

            except ValueError as exc:

                raise SpeciesEvidenceError(
                    f"Non-numeric PAF field: {path}:{number}"
                ) from exc

            if qlen != query_lengths[query]:
                raise SpeciesEvidenceError(
                    "PAF query length mismatch"
                )

            if tlen != target_lengths[target]:
                raise SpeciesEvidenceError(
                    "PAF target length mismatch"
                )

            if not 0 <= qs < qe <= qlen:
                raise SpeciesEvidenceError(
                    "Invalid PAF query coordinates"
                )

            if not 0 <= ts < te <= tlen:
                raise SpeciesEvidenceError(
                    "Invalid PAF target coordinates"
                )

            if strand not in ("+", "-"):
                raise SpeciesEvidenceError(
                    "Invalid PAF strand"
                )

            if not 0 <= matches <= block or block <= 0:
                raise SpeciesEvidenceError(
                    "Invalid PAF alignment statistics"
                )

            # Each match consumes one position on each side. Every
            # other alignment column consumes at least one position.
            query_span = qe - qs
            target_span = te - ts
            if (
                matches > min(query_span, target_span)
                or block + matches > query_span + target_span
            ):
                raise SpeciesEvidenceError(
                    f"Inconsistent PAF counts and spans: {path}:{number}"
                )

            if not 0 <= mapq <= 255:
                raise SpeciesEvidenceError(
                    "Invalid PAF mapping quality"
                )

            segments.append(
                PafSegment(
                    query_id=query,
                    target_id=target,
                    query_length=qlen,
                    query_start=qs,
                    query_end=qe,
                    strand=strand,
                    target_length=tlen,
                    target_start=ts,
                    target_end=te,
                    matches=matches,
                    block=block,
                    mapq=mapq,
                )
            )

    return tuple(segments)


def write_fasta(
    path: Path,
    sequences: dict[str, str],
) -> None:

    with path.open("x") as handle:

        for name, sequence in sequences.items():

            handle.write(
                f">{name}\n{sequence}\n"
            )


def compare_global(
    sequence: str,
    references: tuple[ReferenceGenome, ...],
    workdir: Path,
    threads: int,
) -> GlobalComparisons:
    """Generate pairwise evidence from dual-origin prescreen candidates.

    Each retained biological reference is globally aligned only once.

    The work directory must not already exist. Unresolvable query
    normalization is reported explicitly, without claiming that the
    query lacks biological homology.
    """

    if type(threads) is not int or threads < 1:
        raise ValueError(
            "threads must be a positive integer"
        )

    if not references:
        raise SpeciesEvidenceError(
            "Empty reference panel"
        )

    if len({
        ref.accession
        for ref in references
    }) != len(references):

        raise SpeciesEvidenceError(
            "Duplicate reference accessions"
        )

    with staged_directory(workdir) as attempt:
        return _compare_in_attempt(sequence, references, attempt, threads)


def _compare_in_attempt(
    sequence: str,
    references: tuple[ReferenceGenome, ...],
    workdir: Path,
    threads: int,
) -> GlobalComparisons:
    """Write only to the private directory of this attempt."""

    normalized = normalize_begomovirus(
        sequence
    )

    if normalized.status != "MOTIF_NORMALIZED":

        return GlobalComparisons(
            normalization=normalized
        )

    query = normalized.sequence

    if query is None:
        raise SpeciesEvidenceError(
            "Missing normalized query"
        )

    # Internal identifiers avoid interpreting user accession
    # or contig names as file names or aligner identifiers.

    reference_map = {
        f"r{index:06d}": ref
        for index, ref in enumerate(
            sorted(
                references,
                key=lambda r: r.accession,
            ),
            1,
        )
    }

    target_sequences = {
        key: ref.sequence
        for key, ref in reference_map.items()
    }

    query_views = {
        "normalized": query,
        "rotated_half": rotate(
            query,
            len(query) // 2,
        ),
    }

    target_path = workdir / "references.fasta"

    query_path = workdir / "query-views.fasta"

    paf_path = workdir / "prescreen.paf"

    write_fasta(
        target_path,
        target_sequences,
    )

    write_fasta(
        query_path,
        query_views,
    )

    run_atomic([
        "minimap2",
        "-x", "asm20",
        "-c",
        "--cs=long",
        "-N", "100",
        "-p", "0.3",
        "-t", str(threads),
        str(target_path),
        str(query_path),
    ], stdout=paf_path)

    segments = parse_prescreen_paf(
        paf_path,
        {
            name: len(seq)
            for name, seq in query_views.items()
        },
        {
            name: len(seq)
            for name, seq in target_sequences.items()
        },
    )

    candidate_ids = {
        row.target_id
        for row in segments
    }

    normalized_count = len({
        row.target_id
        for row in segments
        if row.query_id == "normalized"
    })

    half_count = len({
        row.target_id
        for row in segments
        if row.query_id == "rotated_half"
    })

    comparisons = []

    for internal_id in sorted(candidate_ids):

        reference = reference_map[internal_id]

        pair_input = (
            workdir
            / f"{internal_id}.pair.fasta"
        )

        pair_alignment = (
            workdir
            / f"{internal_id}.aligned.fasta"
        )

        write_fasta(
            pair_input,
            {
                "query": query,
                "reference": reference.sequence,
            },
        )

        # One thread per pair preserves the alignment protocol
        # used in the biological characterization.

        run_atomic([
            "mafft",
            "--globalpair",
            "--maxiterate", "1000",
            "--thread", "1",
            "--inputorder",
            str(pair_input),
        ], stdout=pair_alignment)

        aligned = read_strict_fasta(
            pair_alignment
        )

        if set(aligned) != {
            "query",
            "reference",
        }:
            raise SpeciesEvidenceError(
                f"Unexpected alignment identifiers: {pair_alignment}"
            )

        metrics = measure_alignment(
            aligned["query"],
            aligned["reference"],
            query,
            reference.sequence,
        )

        evidence = evidence_from_alignment(
            reference=reference.accession,
            species_id=reference.species_id,
            species=reference.species,
            component=reference.component,
            metrics=metrics,
        )

        comparisons.append(
            CandidateComparison(
                evidence=evidence,
                prescreen_segments=tuple(
                    row
                    for row in segments
                    if row.target_id == internal_id
                ),
            )
        )

    return GlobalComparisons(
        normalization=normalized,
        candidates=tuple(comparisons),
        normalized_candidate_count=normalized_count,
        half_rotated_candidate_count=half_count,
    )
