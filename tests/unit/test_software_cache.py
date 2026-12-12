"""Integration tests for software-aware computational caching."""

import json

import pytest

from plantvirome.cache import (
    build_cache_identity,
    cache_path,
    done_path,
    validate_cache,
)

from plantvirome.config import Config

from plantvirome.execution import (
    ExecutionBlockedError,
    InputChangedError,
    execute_step,
)

from plantvirome.software_identity import (
    SoftwareIdentityError,
    build_software_identity,
)

from plantvirome.transactional import transactional


@pytest.fixture
def project(tmp_path):

    sample = tmp_path / "sample01"

    inputdir = sample / "input"
    inputdir.mkdir(parents=True)

    (inputdir / "reads.fastq").write_text(
        "@read1\nACGTACGT\n+\nIIIIIIII\n"
    )

    output = sample / "qc"
    output.mkdir()

    cfg = Config()

    cfg.provenance.record_environment = False

    return cfg, sample, output


def produce_qc(output):

    (output / "reads.qc.fastq.gz").write_bytes(
        b"synthetic-qc-output"
    )

    (output / "stats.json").write_text(
        '{"reads": 1}'
    )


def provider_a(step, cfg):

    return {
        "schema_version": 1,
        "source_sha256": "revision-A",
        "external_tools": {
            "chopper": {
                "version": "0.15.0",
                "sha256": "binary-A",
            },
        },
    }


def provider_b(step, cfg):

    return {
        "schema_version": 1,
        "source_sha256": "revision-B",
        "external_tools": {
            "chopper": {
                "version": "0.15.0",
                "sha256": "binary-A",
            },
        },
    }


def unavailable_provider(step, cfg):

    raise SoftwareIdentityError(
        "Required executable unavailable"
    )


def run_step(
    project,
    provider=provider_a,
    action=None,
    force=False,
):

    cfg, sample, output = project

    if action is None:

        action = lambda: produce_qc(output)

    return execute_step(
        "qc",
        cfg,
        action,
        sampledir=sample,
        force=force,
        software_provider=provider,
    )


# ============================================================
# CACHE IDENTITY
# ============================================================

def test_software_identity_in_cache(project):

    cfg, sample, output = project

    identity = build_cache_identity(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=provider_a,
    )

    assert identity["software"] == provider_a(
        "qc",
        cfg,
    )


def test_software_identity_persisted(project):

    cfg, sample, output = project

    run_step(project)

    record = json.loads(
        cache_path(output).read_text()
    )

    assert record["identity"]["software"] == (
        provider_a("qc", cfg)
    )


def test_unchanged_software_cache_hit(project):

    run_step(project)

    result = run_step(
        project,
        action=lambda: pytest.fail(
            "Cached computation must not run"
        ),
    )

    assert result.decision.hit


def test_software_change_invalidates_cache(project):

    cfg, sample, output = project

    run_step(project, provider_a)

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=provider_b,
    )

    assert not decision.hit

    assert decision.code == "SOFTWARE_CHANGED"


def test_software_change_reexecutes(project):

    run_step(project, provider_a)

    result = run_step(
        project,
        provider_b,
    )

    assert result.executed

    assert result.decision.code == (
        "SOFTWARE_CHANGED"
    )


# ============================================================
# EXECUTABLE CHANGE
# ============================================================

def test_binary_change_invalidates_cache(project):

    cfg, sample, output = project

    run_step(project)

    def modified_binary(step, cfg):

        identity = provider_a(step, cfg)

        identity["external_tools"]["chopper"][
            "sha256"
        ] = "binary-B"

        return identity

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=modified_binary,
    )

    assert decision.code == "SOFTWARE_CHANGED"


# ============================================================
# SOFTWARE ERRORS
# ============================================================

def test_unavailable_software_blocks_cache(project):

    cfg, sample, output = project

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=unavailable_provider,
    )

    assert decision.code == "SOFTWARE_UNAVAILABLE"

    assert decision.blocking


def test_unavailable_software_blocks_execution(project):

    with pytest.raises(ExecutionBlockedError):

        run_step(
            project,
            unavailable_provider,
            action=lambda: pytest.fail(
                "Blocked action must not execute"
            ),
        )


@pytest.mark.parametrize(
    "invalid_identity",
    [
        None,
        {},
        [],
        "invalid",
        {"bad_value": object()},
    ],
)
def test_invalid_software_identity(
    project,
    invalid_identity,
):

    cfg, sample, output = project

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=lambda step, cfg: (
            invalid_identity
        ),
    )

    assert decision.code == "SOFTWARE_UNAVAILABLE"

    assert decision.blocking


def test_force_cannot_bypass_missing_software(project):

    cfg, sample, output = project

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=unavailable_provider,
        force=True,
    )

    assert decision.blocking

    assert decision.code == "SOFTWARE_UNAVAILABLE"


# ============================================================
# SOFTWARE STABILITY
# ============================================================

def test_software_change_during_execution(project):

    cfg, sample, output = project

    state = {
        "revision": "A",
    }

    def provider(step, cfg):

        return {
            "revision": state["revision"],
        }

    def action():

        produce_qc(output)

        state["revision"] = "B"

    with pytest.raises(InputChangedError) as error:

        run_step(
            project,
            provider,
            action=action,
        )

    assert (
        error.value.decision.code
        == "SOFTWARE_CHANGED"
    )

    assert not cache_path(output).exists()

    assert not done_path(output).exists()


def test_provider_evaluated_after_action(project):

    state = {
        "action_completed": False,
    }

    calls = []

    def provider(step, cfg):

        calls.append(
            state["action_completed"]
        )

        return {
            "revision": "A",
        }

    def action():

        produce_qc(project[2])

        state["action_completed"] = True

    run_step(
        project,
        provider,
        action=action,
    )

    assert False in calls

    assert True in calls


# ============================================================
# DECORATOR AND PROVENANCE
# ============================================================

def test_decorator_software_provider(project):

    cfg, sample, output = project

    @transactional(
        "qc",
        software_provider=provider_a,
    )
    def run_qc(cfg, sampledir):

        produce_qc(sampledir / "qc")

    run_qc(cfg, sample)

    record = json.loads(
        cache_path(output).read_text()
    )

    assert record["identity"]["software"] == (
        provider_a("qc", cfg)
    )


def test_software_provenance_consistency(project):

    cfg, sample, output = project

    @transactional(
        "qc",
        software_provider=provider_a,
    )
    def run_qc(cfg, sampledir):

        produce_qc(sampledir / "qc")

    run_qc(cfg, sample)

    cache = json.loads(
        cache_path(output).read_text()
    )

    provenance = json.loads(
        (
            output / "provenance.json"
        ).read_text()
    )

    assert provenance["software_identity"] == (
        cache["identity"]["software"]
    )


def test_cached_provenance_software_identity(project):

    cfg, sample, output = project

    @transactional(
        "qc",
        software_provider=provider_a,
    )
    def run_qc(cfg, sampledir):

        produce_qc(sampledir / "qc")

    run_qc(cfg, sample)

    run_qc(cfg, sample)

    history = [
        json.loads(path.read_text())

        for path in (
            output / ".provenance"
        ).glob("*.json")
    ]

    cached = next(
        record for record in history
        if record["status"] == "skipped_cached"
    )

    assert cached["software_identity"] == (
        provider_a("qc", cfg)
    )


# ============================================================
# REAL SOURCE FINGERPRINT INTEGRATION
# ============================================================

def test_real_source_change_invalidates_cache(
    project,
    tmp_path,
):

    cfg, sample, output = project

    source_root = tmp_path / "fake-package"
    source_root.mkdir()

    source = source_root / "main.py"

    source.write_text("x = 1")

    def provider(step, cfg):

        return build_software_identity(
            step,
            cfg,
            root=source_root,
            include_tools=False,
        )

    run_step(project, provider)

    source.write_text("x = 2")

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=provider,
    )

    assert decision.code == "SOFTWARE_CHANGED"


# ============================================================
# CACHE POLICY
# ============================================================

def test_legacy_software_identity_is_not_reused(project):

    cfg, sample, output = project

    execute_step(
        "qc",
        cfg,
        lambda: produce_qc(output),
        sampledir=sample,
    )

    decision = validate_cache(
        "qc",
        cfg,
        sampledir=sample,
        software_provider=provider_a,
    )

    assert decision.code == "SOFTWARE_CHANGED"


def test_software_provider_without_provenance(project):

    cfg, sample, output = project

    cfg.provenance.enabled = False

    @transactional(
        "qc",
        software_provider=provider_a,
    )
    def run_qc(cfg, sampledir):

        produce_qc(sampledir / "qc")

    run_qc(cfg, sample)

    assert cache_path(output).exists()

    assert done_path(output).exists()

    assert not (
        output / "provenance.json"
    ).exists()

    record = json.loads(
        cache_path(output).read_text()
    )

    assert record["identity"]["software"] == (
        provider_a("qc", cfg)
    )
