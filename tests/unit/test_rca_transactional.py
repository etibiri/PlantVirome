"""Scientific and transactional integration tests for RCA."""

import csv
import gzip
import hashlib
import json
import random
import shutil

from pathlib import Path

import pytest

from plantvirome.cache import validate_cache
from plantvirome.config import Config
from plantvirome.runner import ToolError
from plantvirome.software_identity import build_software_identity

from plantvirome.steps.rca import (
    classify,
    parse_tidehunter,
    run_rca,
)


THREADS = 2

OUTPUTS = (
    "units.fasta",
    "units.flagged.fasta",
    "reads.tsv",
    "stats.json",
)

CLASSES = {
    "clean",
    "multi",
    "partial",
    "untandem",
}


requires_tidehunter = pytest.mark.skipif(
    shutil.which("TideHunter") is None,
    reason="TideHunter is required",
)


# ============================================================
# Helpers
# ============================================================


def read_json(path):
    return json.loads(path.read_text())


def random_dna(rng, length):
    return "".join(rng.choices("ACGT", k=length))


def reverse_complement(sequence):
    return sequence.translate(
        str.maketrans("ACGT", "TGCA")
    )[::-1]


def rotate(sequence, offset):
    offset %= len(sequence)
    return sequence[offset:] + sequence[:offset]


def circular_equivalent(sequence, reference):

    sequence = sequence.upper()
    reference = reference.upper()

    if len(sequence) != len(reference):
        return False

    reverse = reverse_complement(reference)

    return (
        sequence in reference + reference
        or sequence in reverse + reverse
    )


def write_fastq(path, records):

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with gzip.open(path, "wt") as handle:

        for name, sequence in records.items():

            quality = "I" * len(sequence)

            handle.write(
                f"@{name}\n"
                f"{sequence}\n"
                f"+\n"
                f"{quality}\n"
            )


def read_fasta(path):

    records = {}
    name = None

    with path.open() as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                name = line[1:]

                assert name not in records

                records[name] = ""

            else:

                assert name is not None

                records[name] += line

    return records


def read_tsv(path):

    with path.open() as handle:

        return list(
            csv.DictReader(
                handle,
                delimiter="\t",
            )
        )


def digest(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def output_directory(sample):
    return sample / "rca"


def producer(sample):

    return read_json(
        output_directory(sample)
        / "provenance.json"
    )


def history(sample):

    return [
        read_json(path)
        for path in sorted(
            (
                output_directory(sample)
                / ".provenance"
            ).glob("*.json")
        )
    ]


def cache_decision(cfg, sample, *, threads=THREADS):

    return validate_cache(
        "rca",
        cfg,
        sampledir=sample,
        threads=threads,
        software_provider=build_software_identity,
        require_provenance=cfg.provenance.enabled,
    )


def assert_committed(sample):

    output = output_directory(sample)

    for name in (
        *OUTPUTS,
        ".done",
        ".cache.json",
        ".execution.lock",
        "provenance.json",
    ):

        assert (output / name).is_file(), name

    assert not (output / "tidehunter.tsv").exists()

    record = producer(sample)

    cache = read_json(output / ".cache.json")

    assert cache["status"] == "complete"

    assert record["status"] == "success"

    assert record["transaction"]["state"] == "committed"

    assert (
        cache["producer_attempt_id"]
        == record["attempt_id"]
    )

    archived = read_json(
        output
        / ".provenance"
        / f'{record["attempt_id"]}.json'
    )

    assert record == archived


def assert_scientific_consistency(sample, records):

    output = output_directory(sample)

    rows = read_tsv(output / "reads.tsv")

    clean = read_fasta(output / "units.fasta")

    flagged = read_fasta(
        output / "units.flagged.fasta"
    )

    stats = read_json(output / "stats.json")

    assert set(stats) == CLASSES

    assert len(rows) == len(records)

    assert {row["read"] for row in rows} == set(records)

    assert len(
        {row["read"] for row in rows}
    ) == len(rows)

    assert all(
        row["class"] in CLASSES
        for row in rows
    )

    observed = {
        category: sum(
            row["class"] == category
            for row in rows
        )
        for category in CLASSES
    }

    assert stats == observed

    assert sum(stats.values()) == len(records)

    assert len(clean) == stats["clean"]

    expected_flagged = sum(
        int(row["regions"])
        for row in rows
        if row["class"] in {"multi", "partial"}
    )

    assert len(flagged) == expected_flagged

    clean_ids = {
        header.split("|", 1)[0]
        for header in clean
    }

    flagged_ids = {
        header.split("|", 1)[0]
        for header in flagged
    }

    assert not (clean_ids & flagged_ids)

    assert clean_ids == {
        row["read"]
        for row in rows
        if row["class"] == "clean"
    }

    assert flagged_ids == {
        row["read"]
        for row in rows
        if row["class"] in {"multi", "partial"}
    }

    for row in rows:

        number = int(row["regions"])

        if row["class"] == "clean":
            assert number == 1

        elif row["class"] == "partial":
            assert number == 1

        elif row["class"] == "multi":
            assert number >= 2

        else:
            assert number == 0

        for field in (
            "copies",
            "unit_length",
            "identity",
        ):

            values = (
                row[field].split(",")
                if row[field]
                else []
            )

            assert len(values) == number

    return {
        "rows": rows,
        "clean": clean,
        "flagged": flagged,
        "stats": stats,
    }


# ============================================================
# Scientific fixture
# ============================================================


@pytest.fixture
def rca_case(tmp_path):

    rng = random.Random(20261213)

    sample = tmp_path / "sample01"

    reads = (
        sample
        / "hostdeplete"
        / "reads.nonhost.fastq.gz"
    )

    records = {}

    expected_units = {}

    groups = (
        ("dna_a", 2750, 4),
        ("dna_b", 2700, 5),
        ("alpha", 1350, 6),
        ("delta", 700, 8),
    )

    for group, length, copies in groups:

        unit = random_dna(rng, length)

        for index in range(4):

            name = f"{group}_{index:02d}"

            rotated = rotate(
                unit,
                rng.randrange(length),
            )

            if index % 2:

                rotated = reverse_complement(
                    rotated
                )

            records[name] = rotated * copies

            expected_units[name] = unit

    for index in range(4):

        records[
            f"untandem_{index:02d}"
        ] = random_dna(rng, 3000)

    write_fastq(reads, records)

    cfg = Config()

    cfg.rca.min_copies = 2
    cfg.rca.min_period = 300
    cfg.rca.max_period = 20000
    cfg.rca.min_read_cover = 0.8

    cfg.cache.enabled = True
    cfg.cache.fingerprint_mode = "sha256"
    cfg.cache.verify_outputs = True
    cfg.cache.legacy_policy = "rebuild"

    cfg.provenance.enabled = True
    cfg.provenance.record_commands = True
    cfg.provenance.record_environment = True

    return {
        "cfg": cfg,
        "sample": sample,
        "reads": reads,
        "records": records,
        "expected_units": expected_units,
    }


# ============================================================
# A. Scientific validation with real TideHunter
# ============================================================


@requires_tidehunter
def test_real_tidehunter_scientific_reconstruction(
    rca_case
):

    cfg = rca_case["cfg"]
    sample = rca_case["sample"]

    run_rca(cfg, sample, THREADS)

    result = assert_scientific_consistency(
        sample,
        rca_case["records"],
    )

    expected = rca_case["expected_units"]

    stats = result["stats"]

    assert stats == {
        "clean": 16,
        "multi": 0,
        "partial": 0,
        "untandem": 4,
    }

    observed = {}

    for header, sequence in result["clean"].items():

        name = header.split("|", 1)[0]

        assert name in expected

        assert circular_equivalent(
            sequence,
            expected[name],
        ), (
            name,
            len(sequence),
            len(expected[name]),
        )

        observed[name] = sequence

    assert set(observed) == set(expected)

    assert not result["flagged"]

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


@requires_tidehunter
def test_tidehunter_command_and_provenance(
    rca_case
):

    cfg = rca_case["cfg"]
    sample = rca_case["sample"]

    run_rca(cfg, sample, THREADS)

    record = producer(sample)

    commands = record["commands"]

    assert len(commands) == 1

    command = commands[0]

    assert Path(command["argv"][0]).name == "TideHunter"

    assert command["returncode"] == 0

    assert command["argv"][1:] == [
        "-f", "2",
        "-t", str(THREADS),
        "-c", str(cfg.rca.min_copies),
        "-p", str(cfg.rca.min_period),
        "-P", str(cfg.rca.max_period),
        str(rca_case["reads"]),
    ]

    tool = record[
        "software_identity"
    ]["external_tools"]["TideHunter"]

    assert tool["version"] == "1.5.6"

    assert len(tool["sha256"]) == 64


# ============================================================
# B. Controlled scientific classification
# ============================================================


@pytest.mark.parametrize(
    "regions,min_cover,expected",
    [
        ([], 0.8, "untandem"),
        (
            [
                {
                    "start": 0,
                    "end": 800,
                    "readlen": 1000,
                },
            ],
            0.8,
            "clean",
        ),
        (
            [
                {
                    "start": 0,
                    "end": 799,
                    "readlen": 1000,
                },
            ],
            0.8,
            "partial",
        ),
        (
            [
                {
                    "start": 100,
                    "end": 900,
                    "readlen": 1000,
                },
            ],
            0.8,
            "clean",
        ),
        (
            [
                {
                    "start": 0,
                    "end": 500,
                    "readlen": 1000,
                },
                {
                    "start": 500,
                    "end": 1000,
                    "readlen": 1000,
                },
            ],
            0.8,
            "multi",
        ),
    ],
)
def test_classification_boundaries(
    regions,
    min_cover,
    expected,
):

    assert classify(
        regions,
        min_cover,
    ) == expected


@requires_tidehunter
def test_controlled_tidehunter_regions(
    rca_case,
    monkeypatch,
):

    import plantvirome.steps.rca as module

    cfg = rca_case["cfg"]
    sample = rca_case["sample"]

    rng = random.Random(42)

    unit1 = random_dna(rng, 500)
    unit2 = random_dna(rng, 600)

    records = {
        "clean_read": unit1 * 4,
        "partial_read": (
            unit1 * 2
            + random_dna(rng, 1000)
        ),
        "multi_read": (
            unit1 * 3 + unit2 * 3
        ),
        "untandem_read": random_dna(rng, 2000),
    }

    write_fastq(
        rca_case["reads"],
        records,
    )

    def row(
        name,
        repeat,
        copies,
        start,
        end,
        unit,
    ):

        return "\t".join(
            map(
                str,
                [
                    name,
                    repeat,
                    copies,
                    len(records[name]),
                    start,
                    end,
                    len(unit),
                    100.0,
                    copies,
                    "0",
                    unit,
                ],
            )
        )

    table = "\n".join(
        [
            row(
                "clean_read",
                0,
                4,
                0,
                2000,
                unit1,
            ),
            row(
                "partial_read",
                0,
                2,
                0,
                1000,
                unit1,
            ),
            row(
                "multi_read",
                0,
                3,
                0,
                1500,
                unit1,
            ),
            row(
                "multi_read",
                1,
                3,
                1500,
                3300,
                unit2,
            ),
        ]
    ) + "\n"

    def controlled_run(
        cmd,
        *,
        stdout=None,
        cwd=None,
    ):

        assert Path(cmd[0]).name == "TideHunter"

        Path(stdout).write_text(table)

    monkeypatch.setattr(
        module,
        "run",
        controlled_run,
    )

    run_rca(cfg, sample, THREADS)

    result = assert_scientific_consistency(
        sample,
        records,
    )

    assert result["stats"] == {
        "clean": 1,
        "multi": 1,
        "partial": 1,
        "untandem": 1,
    }

    assert len(result["clean"]) == 1

    assert len(result["flagged"]) == 3

    assert set(result["clean"].values()) == {unit1}

    assert list(
        result["flagged"].values()
    ).count(unit1) == 2

    assert list(
        result["flagged"].values()
    ).count(unit2) == 1

    assert_committed(sample)


@requires_tidehunter
def test_empty_fastq_is_valid_scientific_result(
    rca_case
):

    cfg = rca_case["cfg"]
    sample = rca_case["sample"]

    write_fastq(
        rca_case["reads"],
        {},
    )

    run_rca(cfg, sample, THREADS)

    result = assert_scientific_consistency(
        sample,
        {},
    )

    assert result["stats"] == {
        "clean": 0,
        "multi": 0,
        "partial": 0,
        "untandem": 0,
    }

    assert not result["clean"]
    assert not result["flagged"]
    assert not result["rows"]

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


# ============================================================
# C. Lightweight controlled transaction fixture
# ============================================================


@pytest.fixture
def cached_rca_case(
    rca_case,
    monkeypatch,
):

    import plantvirome.steps.rca as module

    case = rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    calls = []

    def controlled_run(
        cmd,
        *,
        stdout=None,
        cwd=None,
    ):

        assert Path(cmd[0]).name == "TideHunter"

        calls.append(
            [str(argument) for argument in cmd]
        )

        # A valid execution with no detected tandem regions.
        Path(stdout).write_text("")

    monkeypatch.setattr(
        module,
        "run",
        controlled_run,
    )

    case["calls"] = calls

    return case


# ============================================================
# D. Cache publication and reuse
# ============================================================


@requires_tidehunter
def test_rca_cache_reuses_existing_producer(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    before = cache_decision(cfg, sample)

    assert not before.hit
    assert before.code == "CACHE_MISSING"

    run_rca(cfg, sample, THREADS)

    initial = producer(sample)

    output = output_directory(sample)

    files = (
        *OUTPUTS,
        ".cache.json",
        "provenance.json",
    )

    hashes = {
        name: digest(output / name)
        for name in files
    }

    assert cache_decision(cfg, sample).hit

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 1

    assert producer(sample) == initial

    assert hashes == {
        name: digest(output / name)
        for name in files
    }

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == [
        "skipped_cached",
        "success",
    ]

    assert_committed(sample)


@requires_tidehunter
def test_rca_input_change_invalidates_cache(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    records = dict(case["records"])

    records["new_read"] = random_dna(
        random.Random(123),
        3000,
    )

    write_fastq(case["reads"], records)

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code == "INPUT_CHANGED"

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 2

    assert producer(sample)["attempt_id"] != initial

    result = assert_scientific_consistency(
        sample,
        records,
    )

    assert result["stats"]["untandem"] == 21

    assert_committed(sample)


# ============================================================
# E. Configuration invalidation
# ============================================================


@requires_tidehunter
@pytest.mark.parametrize(
    "parameter,value",
    [
        ("min_copies", 3),
        ("min_period", 500),
        ("max_period", 10000),
        ("min_read_cover", 0.9),
    ],
)
def test_rca_parameter_change_invalidates_cache(
    cached_rca_case,
    parameter,
    value,
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    setattr(
        cfg.rca,
        parameter,
        value,
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code == "CONFIG_CHANGED"

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 2

    assert producer(sample)["attempt_id"] != initial

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


@requires_tidehunter
def test_rca_unrelated_configuration_preserves_cache(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    initial = producer(sample)

    cfg.hostdeplete.min_identity = 0.95

    cfg.qc.min_length = 1000

    cfg.assemble.polish_rounds += 1

    cfg.genbank.min_depth += 5

    decision = cache_decision(cfg, sample)

    assert decision.hit

    assert decision.code == "CACHE_HIT"

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 1

    assert producer(sample) == initial


@requires_tidehunter
def test_rca_threads_change_invalidates_cache(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    decision = cache_decision(
        cfg,
        sample,
        threads=THREADS + 1,
    )

    assert not decision.hit

    assert decision.code == "CONFIG_CHANGED"


# ============================================================
# F. Required scientific outputs
# ============================================================


@requires_tidehunter
@pytest.mark.parametrize(
    "filename",
    OUTPUTS,
)
def test_missing_rca_output_triggers_reconstruction(
    cached_rca_case,
    filename,
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    target = (
        output_directory(sample)
        / filename
    )

    target.unlink()

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code == "OUTPUT_MISSING"

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 2

    assert producer(sample)["attempt_id"] != initial

    assert_committed(sample)

    assert_scientific_consistency(
        sample,
        case["records"],
    )


@requires_tidehunter
def test_modified_rca_output_invalidates_cache(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    run_rca(cfg, sample, THREADS)

    target = (
        output_directory(sample)
        / "units.fasta"
    )

    target.write_text(
        ">unexpected_sequence\nACGT\n"
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code == "OUTPUT_CHANGED"

    run_rca(cfg, sample, THREADS)

    assert len(case["calls"]) == 2

    assert target.read_text() == ""

    assert_committed(sample)


# ============================================================
# G. TideHunter failure and recovery
# ============================================================


@requires_tidehunter
def test_tidehunter_failure_and_recovery(
    cached_rca_case,
    monkeypatch,
):

    import plantvirome.steps.rca as module

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    output = output_directory(sample)

    def failing_run(
        cmd,
        *,
        stdout=None,
        cwd=None,
    ):

        assert Path(cmd[0]).name == "TideHunter"

        Path(stdout).write_text(
            "incomplete-tidehunter-output\n"
        )

        raise ToolError(
            "Injected TideHunter failure"
        )

    with monkeypatch.context() as patch:

        patch.setattr(
            module,
            "run",
            failing_run,
        )

        with pytest.raises(
            ToolError,
            match="Injected TideHunter failure",
        ):

            run_rca(cfg, sample, THREADS)

    assert not (output / ".done").exists()

    assert not (output / ".cache.json").exists()

    assert not (output / "provenance.json").exists()

    assert (output / "tidehunter.tsv").is_file()

    attempts = history(sample)

    assert len(attempts) == 1

    assert attempts[0]["status"] == "failed"

    failed_id = attempts[0]["attempt_id"]

    assert not cache_decision(cfg, sample).hit

    # Restore the controlled successful execution.
    run_rca(cfg, sample, THREADS)

    assert_committed(sample)

    assert producer(sample)["attempt_id"] != failed_id

    assert len(case["calls"]) == 1

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == [
        "failed",
        "success",
    ]

    assert_scientific_consistency(
        sample,
        case["records"],
    )

    assert cache_decision(cfg, sample).hit


@requires_tidehunter
def test_rca_rebuild_cleans_owned_intermediates(
    cached_rca_case
):

    case = cached_rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    output = output_directory(sample)

    output.mkdir(parents=True)

    (output / "tidehunter.tsv").write_text(
        "obsolete-alignment-table\n"
    )

    (output / "units.fasta").write_text(
        ">obsolete_unit\nACGT\n"
    )

    notes = output / "research_notes.txt"

    notes.write_text(
        "User research notes; preserve this file.\n"
    )

    expected_digest = digest(notes)

    run_rca(cfg, sample, THREADS)

    assert_committed(sample)

    assert not (output / "tidehunter.tsv").exists()

    assert read_fasta(
        output / "units.fasta"
    ) == {}

    assert notes.is_file()

    assert digest(notes) == expected_digest

    assert_scientific_consistency(
        sample,
        case["records"],
    )


# ============================================================
# H. QC -> Host Depletion -> RCA integration
# ============================================================


from plantvirome.steps.qc import run_qc

from plantvirome.steps.hostdeplete import (
    run_hostdeplete,
)


requires_pipeline_tools = pytest.mark.skipif(
    shutil.which("TideHunter") is None
    or shutil.which("chopper") is None,
    reason="TideHunter and Chopper are required",
)


@requires_pipeline_tools
def test_qc_hostdeplete_rca_end_to_end(
    rca_case
):

    case = rca_case

    cfg = case["cfg"]
    sample = case["sample"]

    original = dict(case["records"])

    raw_records = dict(original)

    rng = random.Random(24)

    for index in range(4):

        raw_records[
            f"short_read_{index}"
        ] = random_dna(rng, 200)

    raw = (
        sample
        / "input"
        / "raw.fastq.gz"
    )

    write_fastq(raw, raw_records)

    # Remove the fixture-generated Host Depletion output.
    # The pipeline must produce its own upstream input.
    case["reads"].unlink()

    cfg.qc.trim_adapters = False
    cfg.qc.min_length = 500
    cfg.qc.min_quality = 10

    cfg.host.references = []

    cfg.assemble.method = "units"

    def execute():

        run_qc(
            cfg,
            sample,
            [raw],
            THREADS,
        )

        run_hostdeplete(
            cfg,
            sample,
            THREADS,
        )

        run_rca(
            cfg,
            sample,
            THREADS,
        )

    execute()

    result = assert_scientific_consistency(
        sample,
        original,
    )

    assert result["stats"] == {
        "clean": 16,
        "multi": 0,
        "partial": 0,
        "untandem": 4,
    }

    assert_committed(sample)

    expected = case["expected_units"]

    for header, sequence in result["clean"].items():

        name = header.split("|", 1)[0]

        assert circular_equivalent(
            sequence,
            expected[name],
        )

    steps = (
        "qc",
        "hostdeplete",
        "rca",
    )

    def producers():

        return {
            step: read_json(
                sample
                / step
                / "provenance.json"
            )
            for step in steps
        }

    initial = producers()

    # All three steps must reuse the cache.
    execute()

    assert producers() == initial

    for step in steps:

        attempts = [
            read_json(path)
            for path in (
                sample / step / ".provenance"
            ).glob("*.json")
        ]

        assert sorted(
            record["status"]
            for record in attempts
        ) == [
            "skipped_cached",
            "success",
        ]

    # An RCA-specific configuration change must not
    # invalidate either upstream scientific step.
    cfg.rca.min_read_cover = 0.9

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code == "CONFIG_CHANGED"

    execute()

    final = producers()

    assert final["qc"] == initial["qc"]

    assert (
        final["hostdeplete"]
        == initial["hostdeplete"]
    )

    assert (
        final["rca"]["attempt_id"]
        != initial["rca"]["attempt_id"]
    )

    assert_committed(sample)

    assert_scientific_consistency(
        sample,
        original,
    )

    assert cache_decision(cfg, sample).hit
