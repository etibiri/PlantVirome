"""Tests for physical resource dependency declarations."""

from pathlib import Path

import pytest

from plantvirome.config import Config, STEPS

from plantvirome.dependencies import (
    StepResources,
    resolve_cohort_samples,
    resolve_read_files,
    step_output_directory,
    step_resources,
)


# ============================================================
# OUTPUT DIRECTORIES
# ============================================================

@pytest.mark.parametrize(
    "step",
    [s for s in STEPS if s != "diversity"],
)
def test_sample_output_directory(step, tmp_path):

    sample = tmp_path / "sample01"

    assert step_output_directory(
        step,
        sampledir=sample,
    ) == sample / step


def test_cohort_output_directory(tmp_path):

    assert step_output_directory(
        "diversity",
        outdir=tmp_path,
    ) == tmp_path / "cohort/diversity"


def test_missing_sample_directory():

    with pytest.raises(ValueError):

        step_output_directory("qc")


def test_missing_cohort_directory():

    with pytest.raises(ValueError):

        step_output_directory("diversity")


# ============================================================
# QC
# ============================================================

def test_qc_default_read_discovery(tmp_path):

    sample = tmp_path / "sample01"

    inputdir = sample / "input"
    inputdir.mkdir(parents=True)

    first = inputdir / "a.fastq.gz"
    second = inputdir / "b.fq.gz"

    first.touch()
    second.touch()

    (inputdir / "README.txt").touch()

    resources = step_resources(
        "qc",
        Config(),
        sampledir=sample,
    )

    assert resources.required_inputs == (
        first,
        second,
    )

    assert resources.required_outputs == (
        sample / "qc/reads.qc.fastq.gz",
        sample / "qc/stats.json",
    )


def test_qc_explicit_input_order(tmp_path):

    first = tmp_path / "a.fastq.gz"
    second = tmp_path / "b.fastq.gz"

    assert resolve_read_files(
        tmp_path,
        [second, first, second],
    ) == (
        second,
        first,
        second,
    )


def test_qc_missing_explicit_input(tmp_path):

    missing = tmp_path / "missing.fastq.gz"

    assert resolve_read_files(
        tmp_path,
        [missing],
    ) == (missing,)


def test_qc_empty_input_directory(tmp_path):

    inputdir = tmp_path / "input"
    inputdir.mkdir()

    assert resolve_read_files(
        tmp_path
    ) == ()


def test_qc_raw_output(tmp_path):

    cfg = Config()

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "raw"

    resources = step_resources(
        "qc",
        cfg,
        sampledir=tmp_path,
    )

    assert (
        tmp_path / "qc/raw.fastq.gz"
        in resources.required_outputs
    )


# ============================================================
# HOST DEPLETION AND RCA
# ============================================================

def test_hostdeplete_resources(tmp_path):

    cfg = Config()

    ref = tmp_path / "host.fasta"
    cfg.host.references = [ref]

    resources = step_resources(
        "hostdeplete",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.databases == (ref,)

    assert resources.required_inputs == (
        tmp_path / "qc/reads.qc.fastq.gz",
    )

    assert (
        tmp_path / "hostdeplete/reads.host.fastq.gz"
        in resources.required_outputs
    )


def test_rca_resources(tmp_path):

    resources = step_resources(
        "rca",
        Config(),
        sampledir=tmp_path,
    )

    assert resources.required_inputs == (
        tmp_path / "hostdeplete/reads.nonhost.fastq.gz",
    )

    assert len(resources.required_outputs) == 4


# ============================================================
# ASSEMBLY
# ============================================================

def test_units_assembly(tmp_path):

    resources = step_resources(
        "assemble",
        Config(),
        sampledir=tmp_path,
    )

    assert resources.required_inputs == (
        tmp_path / "rca/units.fasta",
    )

    assert resources.optional_inputs == (
        tmp_path / "hostdeplete/reads.nonhost.fastq.gz",
    )


@pytest.mark.parametrize(
    "source,expected",
    [
        (
            "nonhost",
            "hostdeplete/reads.nonhost.fastq.gz",
        ),
        ("qc", "qc/reads.qc.fastq.gz"),
        ("raw", "qc/raw.fastq.gz"),
        ("viral", "qc/reads.qc.fastq.gz"),
    ],
)
def test_flye_input_modes(
    source,
    expected,
    tmp_path,
):

    cfg = Config()

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = source

    resources = step_resources(
        "assemble",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.required_inputs == (
        tmp_path / expected,
    )


def test_assembly_without_polishing(tmp_path):

    cfg = Config()
    cfg.assemble.polish_rounds = 0

    resources = step_resources(
        "assemble",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.optional_inputs == ()


def test_assembly_required_takes_precedence(tmp_path):

    cfg = Config()

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "nonhost"

    resources = step_resources(
        "assemble",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.optional_inputs == ()


def test_viral_assembly_database(tmp_path):

    cfg = Config()

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "viral"

    db = tmp_path / "viral.dmnd"

    cfg.databases["viral_protein"] = db

    resources = step_resources(
        "assemble",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.databases == (db,)


def test_missing_viral_assembly_database(tmp_path):

    cfg = Config()

    cfg.assemble.method = "flye"
    cfg.assemble.flye_reads = "viral"

    resources = step_resources(
        "assemble",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.missing_database_keys == (
        "viral_protein",
    )


# ============================================================
# CLASSIFICATION
# ============================================================

def test_classify_required_databases(tmp_path):

    resources = step_resources(
        "classify",
        Config(),
        sampledir=tmp_path,
    )

    assert set(resources.missing_database_keys) == {
        "viral_protein",
        "taxdump",
    }


def test_classify_configured_databases(tmp_path):

    cfg = Config()

    db = tmp_path / "viral.dmnd"
    taxdump = tmp_path / "taxdump"

    cfg.databases = {
        "viral_protein": db,
        "taxdump": taxdump,
    }

    resources = step_resources(
        "classify",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.databases == (
        db,
        taxdump,
    )

    assert not resources.missing_database_keys


# ============================================================
# OPTIONAL STEPS
# ============================================================

@pytest.mark.parametrize(
    "step",
    ["species", "satellite", "variety"],
)
def test_unconfigured_steps(step, tmp_path):

    resources = step_resources(
        step,
        Config(),
        sampledir=tmp_path,
    )

    assert resources == StepResources()


def test_species_reference(tmp_path):

    cfg = Config()

    ref = tmp_path / "reference.fasta"
    cfg.species.reference = ref

    resources = step_resources(
        "species",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.databases == (ref,)

    assert resources.required_outputs == (
        tmp_path / "species/species.tsv",
    )


def test_satellite_optional_taxonomy(tmp_path):

    cfg = Config.model_validate({
        "satellite": {
            "groups": {
                "delta": {
                    "reference": str(
                        tmp_path / "delta.fasta"
                    )
                }
            }
        }
    })

    resources = step_resources(
        "satellite",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.optional_inputs == (
        tmp_path / "classify/taxonomy.tsv",
    )


def test_variety_resources(tmp_path):

    cfg = Config()

    ref = tmp_path / "chloroplast.fasta"

    cfg.host.variety_references = [ref]

    resources = step_resources(
        "variety",
        cfg,
        sampledir=tmp_path,
    )

    assert resources.databases == (ref,)

    assert len(resources.required_outputs) == 3


# ============================================================
# ABUNDANCE
# ============================================================

def test_abundance_resources(tmp_path):

    resources = step_resources(
        "abundance",
        Config(),
        sampledir=tmp_path,
    )

    assert len(resources.required_inputs) == 2

    assert len(resources.required_outputs) == 2


# ============================================================
# COHORT DISCOVERY
# ============================================================

def test_cohort_sample_discovery(tmp_path):

    for sample in ("s2", "s1"):

        out = tmp_path / sample / "abundance"
        out.mkdir(parents=True)

        (out / ".done").touch()

    assert resolve_cohort_samples(
        tmp_path
    ) == ("s1", "s2")


def test_explicit_cohort_order(tmp_path):

    assert resolve_cohort_samples(
        tmp_path,
        ["s2", "s1"],
    ) == ("s2", "s1")


def test_duplicate_cohort_samples(tmp_path):

    with pytest.raises(ValueError):

        resolve_cohort_samples(
            tmp_path,
            ["s1", "s1"],
        )


@pytest.mark.parametrize(
    "sample",
    ["..", "../sample", "/sample", "."],
)
def test_invalid_cohort_sample(
    sample,
    tmp_path,
):

    with pytest.raises(ValueError):

        resolve_cohort_samples(
            tmp_path,
            [sample],
        )


# ============================================================
# DIVERSITY
# ============================================================

def test_diversity_resources(tmp_path):

    resources = step_resources(
        "diversity",
        Config(),
        outdir=tmp_path,
        samples=["s1", "s2"],
    )

    assert resources.samples == (
        "s1",
        "s2",
    )

    assert len(resources.required_inputs) == 4

    assert len(resources.optional_inputs) == 2

    assert len(resources.required_outputs) == 3


def test_diversity_exclude_unclassified(tmp_path):

    cfg = Config()

    cfg.diversity.exclude_unclassified = True

    resources = step_resources(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1"],
    )

    assert len(resources.optional_inputs) == 3

    assert (
        tmp_path / "s1/species/species.tsv"
        in resources.optional_inputs
    )

    assert (
        tmp_path / "s1/satellite/satellites.tsv"
        in resources.optional_inputs
    )


def test_diversity_contamination_output(tmp_path):

    cfg = Config()

    cfg.diversity.blanks = ["blank"]

    resources = step_resources(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1", "blank"],
    )

    assert (
        tmp_path
        / "cohort/diversity/contamination.tsv"
        in resources.required_outputs
    )


def test_diversity_unselected_blank(tmp_path):

    cfg = Config()

    cfg.diversity.blanks = ["blank"]

    resources = step_resources(
        "diversity",
        cfg,
        outdir=tmp_path,
        samples=["s1"],
    )

    assert (
        tmp_path
        / "cohort/diversity/contamination.tsv"
        not in resources.required_outputs
    )


# ============================================================
# GENBANK
# ============================================================

def test_genbank_optional_inputs(tmp_path):

    sample = tmp_path / "sample01"

    resources = step_resources(
        "genbank",
        Config(),
        sampledir=sample,
    )

    assert resources.required_inputs == (
        sample / "assemble/contigs.fasta",
    )

    assert (
        sample / "species/species.tsv"
        in resources.optional_inputs
    )

    assert (
        tmp_path
        / "cohort/diversity/contamination.tsv"
        in resources.optional_inputs
    )

    assert len(resources.required_outputs) == 5


def test_genbank_external_resources(tmp_path):

    cfg = Config()

    cfg.genbank.checkv_db = (
        tmp_path / "checkv_db"
    )

    cfg.genbank.protein_refs = (
        tmp_path / "proteins.faa"
    )

    cfg.genbank.metadata_csv = (
        tmp_path / "metadata.csv"
    )

    resources = step_resources(
        "genbank",
        cfg,
        sampledir=tmp_path / "sample01",
    )

    assert set(resources.databases) == {
        cfg.genbank.checkv_db,
        cfg.genbank.protein_refs,
    }

    assert (
        cfg.genbank.metadata_csv
        in resources.required_inputs
    )


# ============================================================
# COMPLETE REGISTRY
# ============================================================

@pytest.mark.parametrize("step", STEPS)
def test_every_step_has_resource_declaration(
    step,
    tmp_path,
):

    resources = step_resources(
        step,
        Config(),
        sampledir=tmp_path / "sample01",
        outdir=tmp_path,
    )

    assert isinstance(
        resources,
        StepResources,
    )

    assert not (
        set(resources.required_inputs)
        & set(resources.optional_inputs)
    )
