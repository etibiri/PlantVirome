"""Scientific and transactional integration tests for Host Depletion."""

import gzip
import json
import random
import shutil
import hashlib

from pathlib import Path

import pytest

from plantvirome.config import Config
from plantvirome.cache import validate_cache
from plantvirome.software_identity import build_software_identity
from plantvirome.steps.hostdeplete import (
    host_read_ids,
    run_hostdeplete,
)


THREADS = 2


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


def write_fasta(path, identifier, sequence):
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w") as handle:
        handle.write(f">{identifier}\n")

        for start in range(0, len(sequence), 80):
            handle.write(
                sequence[start:start + 80] + "\n"
            )


def write_fastq(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)

    with gzip.open(path, "wt") as handle:

        for name, (sequence, quality) in records.items():

            assert len(sequence) == len(quality)

            handle.write(
                f"@{name}\n"
                f"{sequence}\n"
                f"+\n"
                f"{quality}\n"
            )


def read_fastq(path):
    records = {}

    with gzip.open(path, "rt") as handle:

        while True:

            header = handle.readline()

            if not header:
                break

            sequence = handle.readline().rstrip("\n")
            separator = handle.readline().rstrip("\n")
            quality = handle.readline().rstrip("\n")

            assert header.startswith("@")
            assert separator.startswith("+")
            assert len(sequence) == len(quality)

            name = header[1:].strip().split()[0]

            assert name not in records

            records[name] = (sequence, quality)

    return records


def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def output_directory(sample):
    return sample / "hostdeplete"


def history(sample):
    directory = output_directory(sample) / ".provenance"

    return [
        read_json(path)
        for path in sorted(directory.glob("*.json"))
    ]


def producer(sample):
    return read_json(
        output_directory(sample) / "provenance.json"
    )


def cache_record(sample):
    return read_json(
        output_directory(sample) / ".cache.json"
    )


def cache_decision(cfg, sample, *, threads=THREADS, force=False):

    return validate_cache(
        "hostdeplete",
        cfg,
        sampledir=sample,
        threads=threads,
        force=force,
        software_provider=build_software_identity,
        require_provenance=cfg.provenance.enabled,
    )


def assert_committed(sample, *, provenance=True):

    output = output_directory(sample)

    assert (output / ".done").is_file()
    assert (output / ".cache.json").is_file()
    assert (output / ".execution.lock").is_file()

    cache = cache_record(sample)

    assert cache["status"] == "complete"

    if provenance:

        record = producer(sample)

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

    for name in (
        "reads.nonhost.fastq.gz",
        "reads.host.fastq.gz",
        "stats.json",
    ):
        assert (output / name).is_file()

    assert not (output / "host_panel.fa").exists()
    assert not (output / "host.paf").exists()


def assert_partition(sample, original):

    output = output_directory(sample)

    hosts = read_fastq(
        output / "reads.host.fastq.gz"
    )

    nonhosts = read_fastq(
        output / "reads.nonhost.fastq.gz"
    )

    assert not (hosts.keys() & nonhosts.keys())

    assert hosts.keys() | nonhosts.keys() == original.keys()

    assert {**hosts, **nonhosts} == original

    original_bases = sum(
        len(sequence)
        for sequence, _ in original.values()
    )

    partition_bases = sum(
        len(sequence)
        for sequence, _ in (
            list(hosts.values())
            + list(nonhosts.values())
        )
    )

    assert original_bases == partition_bases

    return hosts, nonhosts


# ============================================================
# Fixtures
# ============================================================


@pytest.fixture
def hd_case(tmp_path):

    rng = random.Random(20261213)

    sample = tmp_path / "sample01"

    qc_input = sample / "qc" / "reads.qc.fastq.gz"

    reference = tmp_path / "references" / "host01.fa"

    reference2 = tmp_path / "references" / "host02.fa"

    host_genome = random_dna(rng, 100_000)

    second_genome = random_dna(rng, 100_000)

    write_fasta(reference, "host01", host_genome)

    write_fasta(reference2, "host02", second_genome)

    records = {}
    expected_hosts = set()
    expected_nonhosts = set()

    for index in range(30):

        start = rng.randrange(
            0, len(host_genome) - 2000
        )

        sequence = host_genome[start:start + 2000]

        name = f"host_forward_{index:03d}"

        records[name] = (
            sequence,
            "I" * len(sequence),
        )

        expected_hosts.add(name)

    for index in range(20):

        start = rng.randrange(
            0, len(host_genome) - 2000
        )

        sequence = reverse_complement(
            host_genome[start:start + 2000]
        )

        name = f"host_reverse_{index:03d}"

        records[name] = (
            sequence,
            "I" * len(sequence),
        )

        expected_hosts.add(name)

    for index in range(50):

        sequence = random_dna(rng, 2000)

        name = f"nonhost_{index:03d}"

        records[name] = (
            sequence,
            "I" * len(sequence),
        )

        expected_nonhosts.add(name)

    write_fastq(qc_input, records)

    cfg = Config()

    cfg.host.references = [reference]

    cfg.hostdeplete.min_identity = 0.8
    cfg.hostdeplete.min_query_cov = 0.5

    cfg.cache.enabled = True
    cfg.cache.fingerprint_mode = "sha256"
    cfg.cache.verify_outputs = True
    cfg.cache.legacy_policy = "rebuild"

    cfg.provenance.enabled = True
    cfg.provenance.record_commands = True
    cfg.provenance.record_environment = True

    return {
        "sample": sample,
        "cfg": cfg,
        "reference": reference,
        "reference2": reference2,
        "host_genome": host_genome,
        "second_genome": second_genome,
        "qc_input": qc_input,
        "records": records,
        "expected_hosts": expected_hosts,
        "expected_nonhosts": expected_nonhosts,
    }


requires_minimap2 = pytest.mark.skipif(
    shutil.which("minimap2") is None,
    reason="Minimap2 is required",
)


# ============================================================
# A. Scientific execution
# ============================================================


@requires_minimap2
def test_real_minimap2_scientific_partition(hd_case):

    case = hd_case
    cfg = case["cfg"]
    sample = case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    hosts, nonhosts = assert_partition(
        sample, case["records"]
    )

    assert set(hosts) == case["expected_hosts"]

    assert set(nonhosts) == case["expected_nonhosts"]

    assert len(hosts) == 50
    assert len(nonhosts) == 50

    assert_committed(sample)


@requires_minimap2
def test_scientific_statistics(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    stats = read_json(
        output_directory(sample) / "stats.json"
    )

    assert stats == {
        "host": 50,
        "nonhost": 50,
        "host_fraction": 0.5,
    }


@requires_minimap2
def test_minimap2_command_and_software_provenance(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    record = producer(sample)

    commands = record["commands"]

    assert len(commands) == 1

    command = commands[0]

    assert Path(command["argv"][0]).name == "minimap2"

    assert command["returncode"] == 0

    assert command["argv"][1:8] == [
        "-c",
        "-x",
        "map-ont",
        "-t",
        str(THREADS),
        "--secondary=no",
        str(output_directory(sample) / "host_panel.fa"),
    ]

    assert command["argv"][-1] == str(
        hd_case["qc_input"]
    )

    tool = record[
        "software_identity"
    ]["external_tools"]["minimap2"]

    assert tool["version"]
    assert len(tool["sha256"]) == 64


def test_no_reference_passes_all_reads(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert not hosts

    assert nonhosts == hd_case["records"]

    stats = read_json(
        output_directory(sample) / "stats.json"
    )

    assert stats == {
        "host": 0,
        "nonhost": 100,
        "host_fraction": 0.0,
    }

    record = producer(sample)

    assert record["status"] == "success"

    assert not record["commands"]

    assert not record[
        "software_identity"
    ]["external_tools"]

    assert_committed(sample)


def test_no_reference_preserves_fastq_bytes(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    output = output_directory(sample)

    assert file_digest(
        output / "reads.nonhost.fastq.gz"
    ) == file_digest(
        hd_case["qc_input"]
    )

    assert read_fastq(
        output / "reads.host.fastq.gz"
    ) == {}


# ============================================================
# B. Cache behaviour
# ============================================================


@requires_minimap2
def test_first_execution_publishes_valid_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    before = cache_decision(cfg, sample)

    assert not before.hit
    assert before.code == "CACHE_MISSING"

    run_hostdeplete(cfg, sample, THREADS)

    after = cache_decision(cfg, sample)

    assert after.hit
    assert after.code == "CACHE_HIT"

    assert_committed(sample)


@requires_minimap2
def test_identical_execution_reuses_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    output = output_directory(sample)

    files = [
        "reads.nonhost.fastq.gz",
        "reads.host.fastq.gz",
        "stats.json",
        ".cache.json",
        "provenance.json",
    ]

    before = {
        name: file_digest(output / name)
        for name in files
    }

    initial_producer = producer(sample)

    run_hostdeplete(cfg, sample, THREADS)

    after = {
        name: file_digest(output / name)
        for name in files
    }

    assert before == after

    assert producer(sample) == initial_producer

    statuses = sorted(
        record["status"]
        for record in history(sample)
    )

    assert statuses == [
        "skipped_cached",
        "success",
    ]


def test_no_reference_cache_hit(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    first = producer(sample)

    assert cache_decision(cfg, sample).hit

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample) == first

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == [
        "skipped_cached",
        "success",
    ]


@requires_minimap2
def test_force_creates_new_producer(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    decision = cache_decision(
        cfg, sample, force=True
    )

    assert not decision.hit
    assert decision.code == "FORCED"

    run_hostdeplete(
        cfg, sample, THREADS, force=True
    )

    assert producer(sample)["attempt_id"] != initial

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == ["success", "success"]

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


# ============================================================
# C. Multiple references
# ============================================================


@requires_minimap2
def test_multiple_host_references(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    records = dict(hd_case["records"])

    second = hd_case["second_genome"]

    expected_hosts = set(
        hd_case["expected_hosts"]
    )

    for index in range(10):

        start = index * 3000

        sequence = second[start:start + 2000]

        name = f"host_second_{index:03d}"

        records[name] = (
            sequence,
            "I" * len(sequence),
        )

        expected_hosts.add(name)

    write_fastq(hd_case["qc_input"], records)

    cfg.host.references = [
        hd_case["reference"],
        hd_case["reference2"],
    ]

    run_hostdeplete(cfg, sample, THREADS)

    hosts, nonhosts = assert_partition(
        sample, records
    )

    assert set(hosts) == expected_hosts

    assert set(nonhosts) == hd_case["expected_nonhosts"]

    assert len(hosts) == 60
    assert len(nonhosts) == 50

    assert_committed(sample)


# ============================================================
# D. Input and database invalidation
# ============================================================


@requires_minimap2
def test_qc_input_content_change_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    records = dict(hd_case["records"])

    sequence = hd_case["host_genome"][1000:3000]

    records["new_host_read"] = (
        sequence,
        "I" * len(sequence),
    )

    write_fastq(hd_case["qc_input"], records)

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.code == "INPUT_CHANGED"

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    hosts, nonhosts = assert_partition(
        sample, records
    )

    assert len(hosts) == 51
    assert len(nonhosts) == 50


@requires_minimap2
def test_reference_content_change_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    # Replace the host reference with an unrelated genome.
    write_fasta(
        hd_case["reference"],
        "host01",
        hd_case["second_genome"],
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.code == "DATABASE_CHANGED"

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert not hosts

    assert len(nonhosts) == 100


@requires_minimap2
def test_reference_path_change_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    alternative = hd_case["reference"].with_name(
        "host01-copy.fa"
    )

    shutil.copyfile(
        hd_case["reference"],
        alternative,
    )

    cfg.host.references = [alternative]

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code in {
        "CONFIG_CHANGED",
        "DATABASE_CHANGED",
    }


@requires_minimap2
def test_adding_reference_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    cfg.host.references.append(
        hd_case["reference2"]
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code in {
        "CONFIG_CHANGED",
        "DATABASE_CHANGED",
    }


@requires_minimap2
def test_reference_order_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = [
        hd_case["reference"],
        hd_case["reference2"],
    ]

    run_hostdeplete(cfg, sample, THREADS)

    cfg.host.references.reverse()

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code in {
        "CONFIG_CHANGED",
        "DATABASE_CHANGED",
    }


# ============================================================
# E. Configuration invalidation
# ============================================================


@requires_minimap2
@pytest.mark.parametrize(
    "parameter,value",
    [
        ("min_identity", 0.95),
        ("min_query_cov", 0.90),
    ],
)
def test_scientific_threshold_invalidates_cache(
    hd_case, parameter, value
):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    setattr(
        cfg.hostdeplete,
        parameter,
        value,
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.code == "CONFIG_CHANGED"


@requires_minimap2
def test_thread_change_invalidates_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    decision = cache_decision(
        cfg, sample, threads=THREADS + 1
    )

    assert not decision.hit
    assert decision.code == "CONFIG_CHANGED"


@requires_minimap2
def test_unrelated_configuration_preserves_cache(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    cfg.host.name = "different descriptive name"

    cfg.host.variety_references = [
        hd_case["reference2"]
    ]

    cfg.assemble.polish_rounds += 1

    cfg.genbank.min_depth += 5

    decision = cache_decision(cfg, sample)

    assert decision.hit
    assert decision.code == "CACHE_HIT"


# ============================================================
# F. Reference configuration transitions
# ============================================================


@requires_minimap2
def test_no_reference_to_reference_transition(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    cfg.host.references = [
        hd_case["reference"]
    ]

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code in {
        "SOFTWARE_CHANGED",
        "CONFIG_CHANGED",
        "DATABASE_CHANGED",
    }

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert len(hosts) == 50
    assert len(nonhosts) == 50

    assert_committed(sample)


@requires_minimap2
def test_reference_to_no_reference_transition(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    cfg.host.references = []

    decision = cache_decision(cfg, sample)

    assert not decision.hit

    assert decision.code in {
        "SOFTWARE_CHANGED",
        "CONFIG_CHANGED",
        "DATABASE_CHANGED",
    }

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert len(hosts) == 0
    assert len(nonhosts) == 100

    assert not producer(sample)["commands"]

    assert_committed(sample)


# ============================================================
# G. Output integrity
# ============================================================


@pytest.mark.parametrize(
    "filename",
    [
        "reads.host.fastq.gz",
        "reads.nonhost.fastq.gz",
        "stats.json",
    ],
)
def test_missing_required_output_triggers_rebuild(
    hd_case, filename
):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    (output_directory(sample) / filename).unlink()

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.code == "OUTPUT_MISSING"

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert not hosts
    assert len(nonhosts) == 100

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


@pytest.mark.parametrize(
    "filename",
    [
        "reads.host.fastq.gz",
        "reads.nonhost.fastq.gz",
        "stats.json",
    ],
)
def test_modified_required_output_triggers_rebuild(
    hd_case, filename
):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    run_hostdeplete(cfg, sample, THREADS)

    initial = producer(sample)["attempt_id"]

    target = output_directory(sample) / filename

    with target.open("ab") as handle:
        handle.write(b"corrupted-output")

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.code == "OUTPUT_CHANGED"

    run_hostdeplete(cfg, sample, THREADS)

    assert producer(sample)["attempt_id"] != initial

    assert_partition(
        sample, hd_case["records"]
    )

    assert_committed(sample)

    assert cache_decision(cfg, sample).hit


# ============================================================
# H. Failed execution and recovery
# ============================================================


def inject_minimap2_failure(monkeypatch):

    import plantvirome.steps.hostdeplete as module

    from plantvirome.runner import ToolError

    def failing_run(cmd, *, stdout=None, cwd=None):

        assert Path(cmd[0]).name == "minimap2"

        assert stdout is not None

        panel = Path(cmd[-2])

        assert panel.is_file()

        # Emulate a partially written alignment file.
        Path(stdout).write_text(
            "incomplete-alignment\n"
        )

        raise ToolError(
            "Injected Minimap2 failure"
        )

    monkeypatch.setattr(
        module,
        "run",
        failing_run,
    )


@requires_minimap2
def test_failed_minimap2_does_not_commit(
    hd_case, monkeypatch
):

    from plantvirome.runner import ToolError

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    inject_minimap2_failure(monkeypatch)

    with pytest.raises(
        ToolError,
        match="Injected Minimap2 failure",
    ):

        run_hostdeplete(
            cfg, sample, THREADS
        )

    output = output_directory(sample)

    assert not (output / ".done").exists()
    assert not (output / ".cache.json").exists()
    assert not (output / "provenance.json").exists()

    assert (output / ".execution.lock").is_file()

    assert (output / "host_panel.fa").is_file()
    assert (output / "host.paf").is_file()

    attempts = history(sample)

    assert len(attempts) == 1

    assert attempts[0]["status"] == "failed"

    decision = cache_decision(cfg, sample)

    assert not decision.hit


@requires_minimap2
def test_recovers_after_minimap2_failure(
    hd_case, monkeypatch
):

    from plantvirome.runner import ToolError

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    with monkeypatch.context() as patch:

        inject_minimap2_failure(patch)

        with pytest.raises(ToolError):

            run_hostdeplete(
                cfg, sample, THREADS
            )

    failed_attempt = history(sample)[0]

    assert failed_attempt["status"] == "failed"

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert_committed(sample)

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert set(hosts) == hd_case["expected_hosts"]
    assert set(nonhosts) == hd_case["expected_nonhosts"]

    attempts = history(sample)

    assert sorted(
        record["status"]
        for record in attempts
    ) == ["failed", "success"]

    assert producer(sample)["attempt_id"] != (
        failed_attempt["attempt_id"]
    )

    assert cache_decision(cfg, sample).hit


@requires_minimap2
def test_failed_forced_rebuild_invalidates_old_cache(
    hd_case, monkeypatch
):

    from plantvirome.runner import ToolError

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    run_hostdeplete(
        cfg, sample, THREADS
    )

    initial = producer(sample)["attempt_id"]

    assert cache_decision(cfg, sample).hit

    with monkeypatch.context() as patch:

        inject_minimap2_failure(patch)

        with pytest.raises(ToolError):

            run_hostdeplete(
                cfg,
                sample,
                THREADS,
                force=True,
            )

    output = output_directory(sample)

    assert not (output / ".done").exists()
    assert not (output / ".cache.json").exists()

    assert not cache_decision(cfg, sample).hit

    attempts = history(sample)

    assert sorted(
        record["status"]
        for record in attempts
    ) == ["failed", "success"]

    # Recover without force or manual cleanup.
    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert producer(sample)["attempt_id"] != initial

    assert_committed(sample)

    assert_partition(
        sample, hd_case["records"]
    )

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == ["failed", "success", "success"]


# ============================================================
# I. Legacy markers and output ownership
# ============================================================


def test_legacy_marker_rebuilds_hostdeplete(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    output = output_directory(sample)

    output.mkdir(parents=True)

    (output / ".done").touch()

    (output / "stats.json").write_text(
        '{"legacy": true}'
    )

    (output / "host.paf").write_text(
        "obsolete alignment"
    )

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert not decision.blocking
    assert decision.code == "LEGACY_CACHE"

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert_committed(sample)

    stats = read_json(
        output / "stats.json"
    )

    assert stats == {
        "host": 0,
        "nonhost": 100,
        "host_fraction": 0.0,
    }


def test_legacy_error_policy_blocks_execution(hd_case):

    from plantvirome.execution import ExecutionBlockedError

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []
    cfg.cache.legacy_policy = "error"

    output = output_directory(sample)

    output.mkdir(parents=True)

    (output / ".done").touch()

    decision = cache_decision(cfg, sample)

    assert not decision.hit
    assert decision.blocking
    assert decision.code == "LEGACY_ERROR"

    with pytest.raises(ExecutionBlockedError):

        run_hostdeplete(
            cfg, sample, THREADS
        )

    assert not (output / ".cache.json").exists()

    assert not (
        output / "reads.nonhost.fastq.gz"
    ).exists()


def test_unmanaged_files_are_preserved(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    output = output_directory(sample)

    output.mkdir(parents=True)

    notes = output / "research-notes.txt"

    notes.write_text(
        "Research metadata; must be preserved.\n"
    )

    expected = file_digest(notes)

    run_hostdeplete(
        cfg, sample, THREADS
    )

    run_hostdeplete(
        cfg, sample, THREADS, force=True
    )

    assert notes.is_file()

    assert file_digest(notes) == expected

    assert_committed(sample)


def test_stale_intermediates_removed_without_reference(
    hd_case
):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    output = output_directory(sample)

    output.mkdir(parents=True)

    # Simulate intermediate files left by a previous
    # interrupted alignment-based execution.

    (output / "host_panel.fa").write_text(
        ">obsolete_reference\nACGT\n"
    )

    (output / "host.paf").write_text(
        "obsolete-alignment\n"
    )

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert_committed(sample)

    hosts, nonhosts = assert_partition(
        sample, hd_case["records"]
    )

    assert not hosts
    assert len(nonhosts) == 100

    assert not producer(sample)["commands"]


def test_hostdeplete_without_provenance(hd_case):

    cfg = hd_case["cfg"]
    sample = hd_case["sample"]

    cfg.host.references = []

    cfg.provenance.enabled = False

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert_committed(
        sample,
        provenance=False,
    )

    assert not (
        output_directory(sample) / "provenance.json"
    ).exists()

    assert cache_decision(cfg, sample).hit

    assert_partition(
        sample, hd_case["records"]
    )

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert cache_decision(cfg, sample).hit


# ============================================================
# J. End-to-end QC -> Host Depletion integration
# ============================================================


from plantvirome.steps.qc import run_qc


requires_qc_and_minimap2 = pytest.mark.skipif(
    shutil.which("chopper") is None
    or shutil.which("minimap2") is None,
    reason="Chopper and Minimap2 are required",
)


@pytest.fixture
def qc_hd_case(hd_case):

    case = hd_case

    cfg = case["cfg"]
    sample = case["sample"]

    records = dict(case["records"])

    # Additional short host reads.
    for index in range(10):

        start = index * 1000

        sequence = case["host_genome"][
            start:start + 200
        ]

        records[f"short_host_{index:03d}"] = (
            sequence,
            "I" * len(sequence),
        )

    # Additional low-quality non-host reads.
    rng = random.Random(42)

    for index in range(10):

        sequence = random_dna(
            rng, 2000
        )

        records[f"low_quality_{index:03d}"] = (
            sequence,
            "&" * len(sequence),
        )

    raw = sample / "input" / "raw.fastq.gz"

    write_fastq(raw, records)

    # Remove the manually prepared QC fixture output.
    # QC must now generate its own scientific results.
    case["qc_input"].unlink()

    cfg.qc.trim_adapters = False
    cfg.qc.min_length = 500
    cfg.qc.min_quality = 10

    cfg.assemble.method = "units"

    case["raw"] = raw
    case["raw_records"] = records

    return case


def qc_cache_decision(cfg, sample, raw):

    return validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        reads=[raw],
        threads=THREADS,
        software_provider=build_software_identity,
        require_provenance=cfg.provenance.enabled,
    )


def qc_producer(sample):

    return read_json(
        sample / "qc" / "provenance.json"
    )


def execute_qc_hd(case):

    cfg = case["cfg"]
    sample = case["sample"]

    run_qc(
        cfg,
        sample,
        [case["raw"]],
        THREADS,
    )

    run_hostdeplete(
        cfg,
        sample,
        THREADS,
    )


@requires_qc_and_minimap2
def test_qc_hostdeplete_end_to_end(qc_hd_case):

    case = qc_hd_case

    cfg = case["cfg"]
    sample = case["sample"]

    execute_qc_hd(case)

    qc_records = read_fastq(
        case["qc_input"]
    )

    assert len(case["raw_records"]) == 120

    assert qc_records == case["records"]

    hosts, nonhosts = assert_partition(
        sample, qc_records
    )

    assert len(hosts) == 50
    assert len(nonhosts) == 50

    assert set(hosts) == case["expected_hosts"]
    assert set(nonhosts) == case["expected_nonhosts"]

    assert qc_cache_decision(
        cfg, sample, case["raw"]
    ).hit

    assert cache_decision(
        cfg, sample
    ).hit

    assert_committed(sample)


@requires_qc_and_minimap2
def test_qc_hostdeplete_reuses_both_caches(qc_hd_case):

    case = qc_hd_case

    sample = case["sample"]

    execute_qc_hd(case)

    initial_qc = qc_producer(sample)

    initial_hd = producer(sample)

    execute_qc_hd(case)

    assert qc_producer(sample) == initial_qc

    assert producer(sample) == initial_hd

    qc_history = [
        read_json(path)
        for path in (
            sample / "qc" / ".provenance"
        ).glob("*.json")
    ]

    assert sorted(
        record["status"]
        for record in qc_history
    ) == [
        "skipped_cached",
        "success",
    ]

    assert sorted(
        record["status"]
        for record in history(sample)
    ) == [
        "skipped_cached",
        "success",
    ]


@requires_qc_and_minimap2
def test_qc_output_change_propagates_to_hostdeplete(
    qc_hd_case
):

    case = qc_hd_case

    cfg = case["cfg"]
    sample = case["sample"]

    execute_qc_hd(case)

    initial_qc = qc_producer(sample)["attempt_id"]

    initial_hd = producer(sample)["attempt_id"]

    # All initial high-quality reads are 2,000 nt.
    # Increasing the threshold removes them all.
    cfg.qc.min_length = 2500

    qc_decision = qc_cache_decision(
        cfg, sample, case["raw"]
    )

    assert not qc_decision.hit
    assert qc_decision.code == "CONFIG_CHANGED"

    run_qc(
        cfg,
        sample,
        [case["raw"]],
        THREADS,
    )

    assert qc_producer(sample)["attempt_id"] != initial_qc

    qc_records = read_fastq(
        case["qc_input"]
    )

    assert qc_records == {}

    hd_decision = cache_decision(
        cfg, sample
    )

    assert not hd_decision.hit
    assert hd_decision.code == "INPUT_CHANGED"

    run_hostdeplete(
        cfg, sample, THREADS
    )

    assert producer(sample)["attempt_id"] != initial_hd

    hosts, nonhosts = assert_partition(
        sample, qc_records
    )

    assert hosts == {}
    assert nonhosts == {}

    stats = read_json(
        output_directory(sample) / "stats.json"
    )

    assert stats == {
        "host": 0,
        "nonhost": 0,
        "host_fraction": 0.0,
    }

    assert cache_decision(
        cfg, sample
    ).hit


@requires_qc_and_minimap2
def test_host_reference_change_does_not_invalidate_qc(
    qc_hd_case
):

    case = qc_hd_case

    cfg = case["cfg"]
    sample = case["sample"]

    execute_qc_hd(case)

    initial_qc = qc_producer(sample)

    initial_hd = producer(sample)["attempt_id"]

    write_fasta(
        case["reference"],
        "host01",
        case["second_genome"],
    )

    assert qc_cache_decision(
        cfg, sample, case["raw"]
    ).hit

    hd_decision = cache_decision(
        cfg, sample
    )

    assert not hd_decision.hit
    assert hd_decision.code == "DATABASE_CHANGED"

    execute_qc_hd(case)

    assert qc_producer(sample) == initial_qc

    assert producer(sample)["attempt_id"] != initial_hd

    qc_records = read_fastq(
        case["qc_input"]
    )

    hosts, nonhosts = assert_partition(
        sample, qc_records
    )

    assert not hosts

    assert len(nonhosts) == 100


@requires_qc_and_minimap2
def test_host_threshold_change_does_not_invalidate_qc(
    qc_hd_case
):

    case = qc_hd_case

    cfg = case["cfg"]
    sample = case["sample"]

    execute_qc_hd(case)

    initial_qc = qc_producer(sample)

    initial_hd = producer(sample)["attempt_id"]

    cfg.hostdeplete.min_query_cov = 0.9

    assert qc_cache_decision(
        cfg, sample, case["raw"]
    ).hit

    hd_decision = cache_decision(
        cfg, sample
    )

    assert not hd_decision.hit
    assert hd_decision.code == "CONFIG_CHANGED"

    execute_qc_hd(case)

    assert qc_producer(sample) == initial_qc

    assert producer(sample)["attempt_id"] != initial_hd

    hosts, nonhosts = assert_partition(
        sample,
        read_fastq(case["qc_input"]),
    )

    assert set(hosts) == case["expected_hosts"]
    assert set(nonhosts) == case["expected_nonhosts"]
