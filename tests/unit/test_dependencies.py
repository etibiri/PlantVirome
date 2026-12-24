"""Tests for PlantVirome scientific dependency projections."""

from pathlib import Path

import pytest

from plantvirome.config import Config, STEPS

from plantvirome.dependencies import (
    DEPENDENCY_SCHEMA_VERSION,
    configuration_digest,
    configuration_projection,
    THREAD_INDEPENDENT_STEPS,
    effective_threads,
    is_configured,
    retains_raw_reads,
    validate_step,
)


# ============================================================
# CACHE CONFIGURATION
# ============================================================

def test_cache_defaults():
    cfg = Config()

    assert cfg.cache.enabled is True
    assert cfg.cache.fingerprint_mode == "fast"
    assert cfg.cache.legacy_policy == "rebuild"
    assert cfg.cache.verify_outputs is True


@pytest.mark.parametrize(
    "options",
    [
        {"fingerprint_mode": "none"},
        {"legacy_policy": "trust"},
        {"unknown_option": True},
    ],
)
def test_invalid_cache_configuration(options):

    with pytest.raises(ValueError):
        Config.model_validate({"cache": options})


# ============================================================
# STEP VALIDATION
# ============================================================

@pytest.mark.parametrize("step", STEPS)
def test_validate_known_steps(step):
    validate_step(step)


def test_unknown_step():

    with pytest.raises(ValueError):
        validate_step("unknown")


@pytest.mark.parametrize("step", STEPS)
def test_all_step_projections(step):

    result = configuration_projection(
        step,
        Config(),
        threads=8,
    )

    assert result["step"] == step
    assert result["threads"] == (None if step in THREAD_INDEPENDENT_STEPS else 8)

    assert (
        result["dependency_schema_version"]
        == DEPENDENCY_SCHEMA_VERSION
    )

    assert "parameters" in result


# ============================================================
# THREAD MANAGEMENT
# ============================================================

def test_default_threads():
    assert effective_threads(Config(threads=4)) == 4


def test_override_threads():
    assert effective_threads(Config(threads=4), 8) == 8


@pytest.mark.parametrize(
    "threads",
    [0, -1, True, 2.5, "8"],
)
def test_invalid_threads(threads):

    with pytest.raises(ValueError):
        effective_threads(Config(), threads)


def test_effective_threads_change_digest():

    cfg = Config()

    assert (
        configuration_digest("qc", cfg, threads=4)
        != configuration_digest("qc", cfg, threads=8)
    )


def test_override_global_threads():

    a = Config(threads=4)
    b = Config(threads=16)

    assert (
        configuration_digest("qc", a, threads=8)
        == configuration_digest("qc", b, threads=8)
    )


# ============================================================
# DETERMINISTIC FINGERPRINTS
# ============================================================

@pytest.mark.parametrize("step", STEPS)
def test_digest_is_deterministic(step):

    a = configuration_digest(step, Config())
    b = configuration_digest(step, Config())

    assert a == b
    assert len(a) == 64
    assert all(c in "0123456789abcdef" for c in a)


def test_dictionary_order_does_not_change_digest():

    a = Config(
        databases={
            "viral_protein": Path("viral.dmnd"),
            "taxdump": Path("taxdump"),
        }
    )

    b = Config(
        databases={
            "taxdump": Path("taxdump"),
            "viral_protein": Path("viral.dmnd"),
        }
    )

    assert (
        configuration_digest("classify", a)
        == configuration_digest("classify", b)
    )


# ============================================================
# QC DEPENDENCIES
# ============================================================

def test_qc_quality_change():

    a = Config()
    b = a.model_copy(deep=True)

    b.qc.min_quality = 15

    assert (
        configuration_digest("qc", a)
        != configuration_digest("qc", b)
    )


def test_qc_length_change():

    a = Config()
    b = a.model_copy(deep=True)

    b.qc.min_length = 1000

    assert (
        configuration_digest("qc", a)
        != configuration_digest("qc", b)
    )


def test_qc_retains_raw_reads():

    a = Config()
    b = a.model_copy(deep=True)

    b.assemble.method = "flye"
    b.assemble.flye_reads = "raw"

    assert retains_raw_reads(a) is False
    assert retains_raw_reads(b) is True

    assert (
        configuration_digest("qc", a)
        != configuration_digest("qc", b)
    )


def test_qc_unrelated_assembly_change():

    a = Config()
    b = a.model_copy(deep=True)

    b.assemble.polish_rounds = 10

    assert (
        configuration_digest("qc", a)
        == configuration_digest("qc", b)
    )


def test_qc_unrelated_classification_change():

    a = Config()
    b = a.model_copy(deep=True)

    b.classify.evalue = 1e-20

    assert (
        configuration_digest("qc", a)
        == configuration_digest("qc", b)
    )


# ============================================================
# HOST DEPLETION
# ============================================================

def test_host_reference_dependency():

    a = Config()
    b = a.model_copy(deep=True)

    b.host.references = [Path("host.fasta")]

    assert (
        configuration_digest("hostdeplete", a)
        != configuration_digest("hostdeplete", b)
    )


# ============================================================
# ASSEMBLY DEPENDENCIES
# ============================================================

def test_viral_assembly_classification_dependency():

    a = Config()
    a.assemble.method = "flye"
    a.assemble.flye_reads = "viral"

    b = a.model_copy(deep=True)

    b.classify.sensitivity = "very-sensitive"

    assert (
        configuration_digest("assemble", a)
        != configuration_digest("assemble", b)
    )


def test_nonviral_assembly_classification_independence():

    a = Config()
    a.assemble.method = "flye"
    a.assemble.flye_reads = "nonhost"

    b = a.model_copy(deep=True)

    b.classify.sensitivity = "very-sensitive"

    assert (
        configuration_digest("assemble", a)
        == configuration_digest("assemble", b)
    )


def test_viral_assembly_database_dependency():

    a = Config()
    a.assemble.method = "flye"
    a.assemble.flye_reads = "viral"

    b = a.model_copy(deep=True)

    b.databases["viral_protein"] = Path("viral.dmnd")

    assert (
        configuration_digest("assemble", a)
        != configuration_digest("assemble", b)
    )


def test_flye_multimer_collapse_rca_dependency():

    a = Config()
    a.assemble.method = "flye"
    a.assemble.flye_collapse_multimers = True

    b = a.model_copy(deep=True)

    b.rca.min_period = 1000

    assert (
        configuration_digest("assemble", a)
        != configuration_digest("assemble", b)
    )


def test_flye_without_multimer_collapse():

    a = Config()
    a.assemble.method = "flye"
    a.assemble.flye_collapse_multimers = False

    b = a.model_copy(deep=True)

    b.rca.min_period = 1000

    assert (
        configuration_digest("assemble", a)
        == configuration_digest("assemble", b)
    )


# ============================================================
# CLASSIFICATION
# ============================================================

@pytest.mark.parametrize(
    "key",
    ["viral_protein", "taxdump"],
)
def test_classification_database_dependency(key):

    a = Config()
    b = a.model_copy(deep=True)

    b.databases[key] = Path("new_database")

    assert (
        configuration_digest("classify", a)
        != configuration_digest("classify", b)
    )


# ============================================================
# OPTIONAL STEPS
# ============================================================

@pytest.mark.parametrize(
    "step",
    ["species", "satellite", "variety"],
)
def test_optional_steps_disabled(step):

    assert is_configured(step, Config()) is False


def test_species_activation():

    a = Config()
    b = a.model_copy(deep=True)

    b.species.reference = Path("reference.fasta")

    assert not is_configured("species", a)
    assert is_configured("species", b)

    assert (
        configuration_digest("species", a)
        != configuration_digest("species", b)
    )


def test_satellite_activation():

    a = Config()

    b = Config.model_validate({
        "satellite": {
            "groups": {
                "alphasatellite": {
                    "reference": "alpha.fasta"
                }
            }
        }
    })

    assert not is_configured("satellite", a)
    assert is_configured("satellite", b)

    assert (
        configuration_digest("satellite", a)
        != configuration_digest("satellite", b)
    )


def test_variety_activation():

    a = Config()
    b = a.model_copy(deep=True)

    b.host.variety_references = [
        Path("chloroplast.fasta")
    ]

    assert not is_configured("variety", a)
    assert is_configured("variety", b)

    assert (
        configuration_digest("variety", a)
        != configuration_digest("variety", b)
    )


# ============================================================
# GENBANK
# ============================================================

def test_genbank_species_taxon_dependency():

    a = Config()
    b = a.model_copy(deep=True)

    b.species.taxon = "Begomovirus"

    assert (
        configuration_digest("genbank", a)
        != configuration_digest("genbank", b)
    )


# ============================================================
# INFRASTRUCTURE INDEPENDENCE
# ============================================================

@pytest.mark.parametrize("step", STEPS)
def test_infrastructure_settings_do_not_change_digest(step):

    a = Config()
    b = a.model_copy(deep=True)

    b.provenance.enabled = False
    b.cache.fingerprint_mode = "sha256"
    b.cache.enabled = False
    b.slurm.partition = "normal"
    b.slurm.default.cpus = 16
    b.slurm.default.mem_gb = 64
    b.slurm.default.time = "24:00:00"

    assert (
        configuration_digest(step, a)
        == configuration_digest(step, b)
    )


@pytest.mark.parametrize("step", ["species", "satellite", "abundance", "variety"])
def test_thread_independent_steps_share_one_digest(step):
    cfg = Config()
    assert configuration_digest(step, cfg, threads=2) == configuration_digest(step, cfg, threads=16)
    with pytest.raises(ValueError):
        configuration_digest(step, cfg, threads=0)


@pytest.mark.parametrize("step", ["qc", "hostdeplete", "rca", "assemble", "classify"])
def test_other_steps_keep_threads_in_the_digest(step):
    cfg = Config()
    assert configuration_digest(step, cfg, threads=2) != configuration_digest(step, cfg, threads=16)
