"""Scientific and transactional regression tests for PlantVirome QC.

These tests use the real Chopper executable and the production
transactional execution engine.
"""

from __future__ import annotations

import gzip
import json
import shutil

from pathlib import Path

import pytest

from plantvirome.cache import validate_cache
from plantvirome.config import Config
from plantvirome.software_identity import build_software_identity
from plantvirome.steps.qc import run_qc


pytestmark = pytest.mark.skipif(
    shutil.which("chopper") is None,
    reason="Chopper is required for scientific QC validation",
)


# ============================================================
# Synthetic scientific data
# ============================================================


def fastq_record(
    name: str,
    length: int,
    quality: int,
) -> str:

    sequence = (
        "ACGT" * ((length + 3) // 4)
    )[:length]

    return (
        f"@{name}\n"
        f"{sequence}\n"
        "+\n"
        f"{chr(quality + 33) * length}\n"
    )


@pytest.fixture
def project(tmp_path):

    sample = tmp_path / "sample01"

    input_dir = sample / "input"

    input_dir.mkdir(parents=True)

    reads = input_dir / "reads.fastq"

    records = [
        fastq_record(
            f"valid_{index}",
            3000,
            40,
        )
        for index in range(8)
    ]

    records.append(
        fastq_record("too_short", 200, 40)
    )

    records.append(
        fastq_record("low_quality", 3000, 5)
    )

    reads.write_text("".join(records))

    cfg = Config()

    cfg.qc.min_length = 500
    cfg.qc.min_quality = 10
    cfg.qc.trim_adapters = False

    cfg.cache.enabled = True
    cfg.cache.fingerprint_mode = "sha256"
    cfg.cache.verify_outputs = True
    cfg.cache.legacy_policy = "rebuild"

    cfg.provenance.enabled = True
    cfg.provenance.record_environment = False
    cfg.provenance.record_commands = True

    cfg.assemble.method = "units"

    return sample, cfg, reads


# ============================================================
# Execution and inspection helpers
# ============================================================


def execute(
    sample,
    cfg,
    *,
    force=False,
    reads=None,
    threads=1,
):

    return run_qc(
        cfg,
        sample,
        reads=reads,
        threads=threads,
        force=force,
    )


def decision(
    sample,
    cfg,
    *,
    reads=None,
    threads=1,
):

    return validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        reads=reads,
        threads=threads,
        software_provider=build_software_identity,
        require_provenance=cfg.provenance.enabled,
    )


def output_dir(sample):

    return sample / "qc"


def read_json(path):

    return json.loads(
        Path(path).read_text()
    )


def stats(sample):

    return read_json(
        output_dir(sample) / "stats.json"
    )


def cache_record(sample):

    return read_json(
        output_dir(sample) / ".cache.json"
    )


def producer_id(sample):

    return cache_record(
        sample
    )["producer_attempt_id"]


def provenance_attempts(sample):

    return [
        read_json(path)
        for path in sorted(
            (
                output_dir(sample) / ".provenance"
            ).glob("*.json")
        )
    ]


def read_fastq(path):

    records = []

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

            records.append({
                "id": header.strip()[1:].split()[0],
                "sequence": sequence,
                "quality": quality,
            })

    return records


# ============================================================
# QC-01: scientific filtering
# ============================================================


def test_real_chopper_filtering(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    report = stats(sample)

    assert report["raw"]["reads"] == 10
    assert report["raw"]["bases"] == 27200

    assert report["filtered"]["reads"] == 8
    assert report["filtered"]["bases"] == 24000
    assert report["filtered"]["n50"] == 3000
    assert report["filtered"]["max"] == 3000
    assert report["filtered"]["mean"] == 3000

    records = read_fastq(
        output_dir(sample) / "reads.qc.fastq.gz"
    )

    assert len(records) == 8

    assert {
        record["id"]
        for record in records
    } == {
        f"valid_{index}"
        for index in range(8)
    }

    assert all(
        len(record["sequence"]) == 3000
        for record in records
    )


# ============================================================
# QC-02: initial transaction
# ============================================================


def test_initial_transaction_metadata(project):

    sample, cfg, _ = project

    initial = decision(sample, cfg)

    assert not initial.hit
    assert initial.code == "CACHE_MISSING"

    execute(sample, cfg)

    output = output_dir(sample)

    assert (output / ".done").is_file()
    assert (output / ".cache.json").is_file()
    assert (output / ".execution.lock").is_file()
    assert (output / "provenance.json").is_file()

    assert decision(sample, cfg).hit

    assert cache_record(sample)["status"] == "complete"


# ============================================================
# QC-03: cache reuse
# ============================================================


def test_identical_execution_reuses_cache(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    first_producer = producer_id(sample)

    output = (
        output_dir(sample)
        / "reads.qc.fastq.gz"
    )

    before = output.stat()
    original_content = output.read_bytes()

    execute(sample, cfg)

    after = output.stat()

    assert producer_id(sample) == first_producer

    assert before.st_ino == after.st_ino
    assert before.st_mtime_ns == after.st_mtime_ns

    assert output.read_bytes() == original_content

    assert decision(sample, cfg).hit

    attempts = provenance_attempts(sample)

    assert len(attempts) == 2

    assert sorted(
        record["status"]
        for record in attempts
    ) == [
        "skipped_cached",
        "success",
    ]


# ============================================================
# QC-04: minimum length invalidation
# ============================================================


def test_minimum_length_change(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    cfg.qc.min_length = 3500

    observed = decision(sample, cfg)

    assert not observed.hit
    assert observed.code == "CONFIG_CHANGED"

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 0
    assert stats(sample)["filtered"]["bases"] == 0

    assert read_fastq(
        output_dir(sample) / "reads.qc.fastq.gz"
    ) == []

    assert decision(sample, cfg).hit


# ============================================================
# QC-05: minimum quality invalidation
# ============================================================


def test_minimum_quality_change(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    cfg.qc.min_quality = 3

    assert (
        decision(sample, cfg).code
        == "CONFIG_CHANGED"
    )

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 9
    assert stats(sample)["filtered"]["bases"] == 27000

    assert decision(sample, cfg).hit


# ============================================================
# QC-06: unrelated configuration
# ============================================================


def test_unrelated_configuration_preserves_cache(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    cfg.assemble.polish_rounds += 1

    assert decision(sample, cfg).hit

    execute(sample, cfg)

    assert producer_id(sample) == previous


# ============================================================
# QC-07: input modification
# ============================================================


def test_input_change_recomputes_qc(project):

    sample, cfg, reads = project

    execute(sample, cfg)

    previous = producer_id(sample)

    with reads.open("a") as handle:

        handle.write(
            fastq_record(
                "additional_valid",
                3000,
                40,
            )
        )

    assert (
        decision(sample, cfg).code
        == "INPUT_CHANGED"
    )

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["raw"]["reads"] == 11
    assert stats(sample)["filtered"]["reads"] == 9

    assert decision(sample, cfg).hit


# ============================================================
# QC-08: missing scientific output
# ============================================================


def test_missing_output_recomputes_qc(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    (
        output_dir(sample) / "stats.json"
    ).unlink()

    assert (
        decision(sample, cfg).code
        == "OUTPUT_MISSING"
    )

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 8

    assert decision(sample, cfg).hit


# ============================================================
# QC-09: modified scientific output
# ============================================================


def test_modified_output_recomputes_qc(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    (
        output_dir(sample) / "stats.json"
    ).write_text('{"invalid": true}')

    assert (
        decision(sample, cfg).code
        == "OUTPUT_CHANGED"
    )

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 8

    assert decision(sample, cfg).hit


# ============================================================
# QC-10: forced execution
# ============================================================


def test_forced_execution_creates_new_producer(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    execute(
        sample,
        cfg,
        force=True,
    )

    assert producer_id(sample) != previous

    assert len(
        provenance_attempts(sample)
    ) == 2

    assert decision(sample, cfg).hit


# ============================================================
# QC-11: conditional raw-read retention
# ============================================================


def test_raw_read_retention(project):

    sample, cfg, _ = project

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "raw"

    execute(sample, cfg)

    raw = output_dir(sample) / "raw.fastq.gz"

    assert raw.is_file()

    assert len(read_fastq(raw)) == 10

    assert decision(sample, cfg).hit


# ============================================================
# QC-12: raw retention invalidation
# ============================================================


def test_raw_retention_change_invalidates_cache(project):

    sample, cfg, _ = project

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "raw"

    execute(sample, cfg)

    previous = producer_id(sample)

    raw = output_dir(sample) / "raw.fastq.gz"

    assert raw.is_file()

    cfg.assemble.flye_reads = "qc"

    assert (
        decision(sample, cfg).code
        == "CONFIG_CHANGED"
    )

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert not raw.exists()

    assert decision(sample, cfg).hit


# ============================================================
# QC-13: intermediate file cleanup
# ============================================================


def test_intermediate_files_cleaned(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    output = output_dir(sample)

    for name in (
        "raw.fastq.gz",
        "trimmed.fastq.gz",
        "reads.qc.fastq",
    ):

        assert not (output / name).exists(), name

    assert (output / "reads.qc.fastq.gz").is_file()
    assert (output / "stats.json").is_file()


# ============================================================
# QC-14: legacy cache migration
# ============================================================


def test_legacy_done_marker_rebuilt(project):

    sample, cfg, _ = project

    output = output_dir(sample)

    output.mkdir()

    (output / ".done").touch()

    observed = decision(sample, cfg)

    assert not observed.hit
    assert observed.code == "LEGACY_CACHE"

    execute(sample, cfg)

    assert decision(sample, cfg).hit

    assert stats(sample)["filtered"]["reads"] == 8


# ============================================================
# QC-15: disabled cache
# ============================================================


def test_disabled_cache_runs_every_time(project):

    sample, cfg, _ = project

    cfg.cache.enabled = False

    execute(sample, cfg)
    execute(sample, cfg)

    output = output_dir(sample)

    assert (output / ".done").is_file()

    assert not (
        output / ".cache.json"
    ).exists()

    attempts = provenance_attempts(sample)

    assert len(attempts) == 2

    assert all(
        record["status"] == "success"
        for record in attempts
    )


# ============================================================
# QC-16: computational provenance
# ============================================================


def test_chopper_recorded_in_provenance(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    output = output_dir(sample)

    producer = read_json(
        output / "provenance.json"
    )

    assert producer["status"] == "success"

    assert (
        producer["attempt_id"]
        == producer_id(sample)
    )

    identity = producer["software_identity"]

    assert "chopper" in identity["external_tools"]

    chopper = identity["external_tools"]["chopper"]

    assert len(chopper["sha256"]) == 64

    assert producer["commands"]

    assert any(
        "chopper" in str(command)
        for command in producer["commands"]
    )

    history = read_json(
        output
        / ".provenance"
        / f"{producer_id(sample)}.json"
    )

    assert producer == history

    assert decision(sample, cfg).hit


# ============================================================
# QC-17: compressed FASTQ input
# ============================================================


def test_gzip_input(project):

    sample, cfg, reads = project

    compressed = reads.with_suffix(
        ".fastq.gz"
    )

    with reads.open("rb") as source:

        with gzip.open(
            compressed,
            "wb",
        ) as destination:

            shutil.copyfileobj(
                source,
                destination,
            )

    reads.unlink()

    execute(sample, cfg)

    assert stats(sample)["raw"]["reads"] == 10
    assert stats(sample)["filtered"]["reads"] == 8

    assert decision(sample, cfg).hit


# ============================================================
# QC-18: multiple input files
# ============================================================


def test_multiple_fastq_inputs(project):

    sample, cfg, reads = project

    additional = (
        reads.parent / "additional.fastq.gz"
    )

    with gzip.open(
        additional,
        "wt",
    ) as handle:

        handle.write(
            fastq_record(
                "additional_valid",
                3000,
                40,
            )
        )

    execute(sample, cfg)

    assert stats(sample)["raw"]["reads"] == 11
    assert stats(sample)["filtered"]["reads"] == 9
    assert stats(sample)["filtered"]["bases"] == 27000

    assert decision(sample, cfg).hit


# ============================================================
# QC-19: explicit input selection
# ============================================================


def test_explicit_read_selection(project):

    sample, cfg, reads = project

    alternative = (
        sample / "alternative.fastq"
    )

    alternative.write_text(
        fastq_record(
            "selected_read",
            3000,
            40,
        )
    )

    execute(
        sample,
        cfg,
        reads=[alternative],
    )

    assert stats(sample)["raw"]["reads"] == 1
    assert stats(sample)["filtered"]["reads"] == 1

    assert decision(
        sample,
        cfg,
        reads=[alternative],
    ).hit

    assert not decision(
        sample,
        cfg,
        reads=[reads],
    ).hit


# ============================================================
# QC-20: thread configuration
# ============================================================


def test_thread_change_invalidates_cache(project):

    sample, cfg, _ = project

    execute(
        sample,
        cfg,
        threads=1,
    )

    observed = decision(
        sample,
        cfg,
        threads=2,
    )

    assert not observed.hit
    assert observed.code == "CONFIG_CHANGED"

    previous = producer_id(sample)

    execute(
        sample,
        cfg,
        threads=2,
    )

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 8

    assert decision(
        sample,
        cfg,
        threads=2,
    ).hit


# ============================================================
# QC-21: maximum read length
# ============================================================


def test_maximum_length_filtering(project):

    sample, cfg, reads = project

    with reads.open("a") as handle:

        handle.write(
            fastq_record(
                "too_long",
                5000,
                40,
            )
        )

    cfg.qc.max_length = 4000

    execute(sample, cfg)

    report = stats(sample)

    assert report["raw"]["reads"] == 11
    assert report["raw"]["bases"] == 32200

    assert report["filtered"]["reads"] == 8
    assert report["filtered"]["bases"] == 24000

    records = read_fastq(
        output_dir(sample) / "reads.qc.fastq.gz"
    )

    assert all(
        len(record["sequence"]) <= 4000
        for record in records
    )

    assert "too_long" not in {
        record["id"]
        for record in records
    }

    assert decision(sample, cfg).hit


# ============================================================
# QC-22: maximum length cache invalidation
# ============================================================


def test_maximum_length_change_invalidates_cache(project):

    sample, cfg, _ = project

    execute(sample, cfg)

    previous = producer_id(sample)

    cfg.qc.max_length = 2500

    observed = decision(sample, cfg)

    assert not observed.hit
    assert observed.code == "CONFIG_CHANGED"

    execute(sample, cfg)

    assert producer_id(sample) != previous

    assert stats(sample)["filtered"]["reads"] == 0

    assert decision(sample, cfg).hit


# ============================================================
# QC-23: strict legacy cache policy
# ============================================================


def test_legacy_error_policy_blocks_execution(project):

    from plantvirome.execution import ExecutionBlockedError

    sample, cfg, _ = project

    cfg.cache.legacy_policy = "error"

    output = output_dir(sample)

    output.mkdir()

    (output / ".done").touch()

    observed = decision(sample, cfg)

    assert not observed.hit
    assert observed.blocking

    assert observed.code == "LEGACY_ERROR"

    with pytest.raises(ExecutionBlockedError):

        execute(sample, cfg)

    assert (output / ".done").exists()

    assert not (output / ".cache.json").exists()

    assert not (
        output / "reads.qc.fastq.gz"
    ).exists()


# ============================================================
# QC-24: provenance disabled
# ============================================================


def test_qc_without_provenance(project):

    sample, cfg, _ = project

    cfg.provenance.enabled = False

    execute(sample, cfg)

    output = output_dir(sample)

    assert (output / ".done").is_file()

    assert (output / ".cache.json").is_file()

    assert not (
        output / "provenance.json"
    ).exists()

    assert cache_record(sample)[
        "provenance_required"
    ] is False

    assert stats(sample)["filtered"]["reads"] == 8

    assert decision(sample, cfg).hit


# ============================================================
# QC-25: scientific failure does not commit transaction
# ============================================================


def test_scientific_failure_does_not_commit(
    project,
    monkeypatch,
):

    import plantvirome.steps.qc as qc_module

    from plantvirome.runner import ToolError

    sample, cfg, _ = project

    original_run = qc_module.run

    def failing_run(command, *args, **kwargs):

        if str(command[0]) == "chopper":

            partial = (
                output_dir(sample) / "reads.qc.fastq"
            )

            partial.write_text("partial FASTQ\n")

            raise ToolError(
                "Injected Chopper execution failure"
            )

        return original_run(
            command,
            *args,
            **kwargs,
        )

    monkeypatch.setattr(
        qc_module,
        "run",
        failing_run,
    )

    with pytest.raises(
        ToolError,
        match="Injected Chopper execution failure",
    ):

        execute(sample, cfg)

    output = output_dir(sample)

    assert not (output / ".done").exists()

    assert not (
        output / ".cache.json"
    ).exists()

    assert not (
        output / "provenance.json"
    ).exists()

    attempts = provenance_attempts(sample)

    assert len(attempts) == 1

    assert attempts[0]["status"] == "failed"

    assert not decision(sample, cfg).hit


# ============================================================
# QC-26: recovery after scientific failure
# ============================================================


def test_recovery_after_scientific_failure(
    project,
    monkeypatch,
):

    import plantvirome.steps.qc as qc_module

    from plantvirome.runner import ToolError

    sample, cfg, _ = project

    def failing_run(command, *args, **kwargs):

        partial = (
            output_dir(sample) / "reads.qc.fastq"
        )

        partial.write_text("incomplete scientific output\n")

        raise ToolError(
            "Injected temporary failure"
        )

    with monkeypatch.context() as patch:

        patch.setattr(
            qc_module,
            "run",
            failing_run,
        )

        with pytest.raises(ToolError):

            execute(sample, cfg)

    # The real Chopper executable is restored here.

    execute(sample, cfg)

    output = output_dir(sample)

    assert (output / ".done").is_file()

    assert (output / ".cache.json").is_file()

    assert stats(sample)["filtered"]["reads"] == 8

    assert stats(sample)["filtered"]["bases"] == 24000

    assert not (
        output / "reads.qc.fastq"
    ).exists()

    assert sorted(
        record["status"]
        for record in provenance_attempts(sample)
    ) == [
        "failed",
        "success",
    ]

    assert decision(sample, cfg).hit


# ============================================================
# QC-27: failed forced execution invalidates old cache
# ============================================================


def test_failed_forced_execution_invalidates_old_cache(
    project,
    monkeypatch,
):

    import plantvirome.steps.qc as qc_module

    from plantvirome.runner import ToolError

    sample, cfg, _ = project

    execute(sample, cfg)

    assert decision(sample, cfg).hit

    def failing_run(command, *args, **kwargs):

        raise ToolError(
            "Injected forced execution failure"
        )

    with monkeypatch.context() as patch:

        patch.setattr(
            qc_module,
            "run",
            failing_run,
        )

        with pytest.raises(ToolError):

            execute(
                sample,
                cfg,
                force=True,
            )

    output = output_dir(sample)

    assert not (output / ".done").exists()

    assert not (
        output / ".cache.json"
    ).exists()

    assert not decision(sample, cfg).hit

    # A subsequent real scientific execution must recover.

    execute(sample, cfg)

    assert decision(sample, cfg).hit

    assert stats(sample)["filtered"]["reads"] == 8

    assert sorted(
        record["status"]
        for record in provenance_attempts(sample)
    ) == [
        "failed",
        "success",
        "success",
    ]
