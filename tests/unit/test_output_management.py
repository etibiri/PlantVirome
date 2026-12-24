"""Tests for scientific output quarantine."""

import pytest

from plantvirome.output_management import (
    OutputManagementError,
    OutputQuarantine,
    discard_quarantine,
    owned_output_paths,
    quarantine_outputs,
)

from plantvirome.provenance import output_files


def test_qc_owned_outputs(tmp_path):

    names = {
        p.name
        for p in owned_output_paths(
            "qc",
            tmp_path,
        )
    }

    assert names == {
        "reads.qc.fastq.gz",
        "stats.json",
        "raw.fastq.gz",
        "trimmed.fastq.gz",
        "reads.qc.fastq",
    }


def test_unregistered_step(tmp_path):

    assert owned_output_paths(
        "genbank",
        tmp_path,
    ) == ()


def test_migrated_legacy_steps_are_registered(tmp_path):
    assert {p.name for p in owned_output_paths("satellite", tmp_path)} == {"satellites.tsv"}
    assert {p.name for p in owned_output_paths("abundance", tmp_path)} >= {"abundance.tsv", "chimeras.tsv"}
    assert {p.name for p in owned_output_paths("variety", tmp_path)} >= {
        "coverage.tsv", "variants.tsv", "consensus.fasta"}


def test_species_owned_outputs(tmp_path):
    assert set(owned_output_paths("species", tmp_path)) == {
        tmp_path / "species.tsv",
        tmp_path / "contigs_vs_refs.paf",
    }


def test_unknown_step(tmp_path):

    with pytest.raises(ValueError):

        owned_output_paths(
            "unknown",
            tmp_path,
        )


def test_empty_output_directory(tmp_path):

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    assert result == OutputQuarantine()

    assert not (
        tmp_path / ".quarantine"
    ).exists()


def test_quarantine_preserves_content(tmp_path):

    original = tmp_path / "reads.qc.fastq.gz"

    original.write_bytes(
        b"previous-scientific-result"
    )

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    assert not original.exists()

    assert len(result.files) == 1

    assert (
        result.files[0].archived.read_bytes()
        == b"previous-scientific-result"
    )


def test_multiple_outputs(tmp_path):

    for name in (
        "reads.qc.fastq.gz",
        "stats.json",
        "raw.fastq.gz",
    ):

        (tmp_path / name).touch()

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    assert len(result.files) == 3


def test_user_files_are_preserved(tmp_path):

    scientific = (
        tmp_path / "reads.qc.fastq.gz"
    )

    user_file = (
        tmp_path / "research_notes.txt"
    )

    scientific.touch()

    user_file.write_text(
        "Important research notes"
    )

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    assert not scientific.exists()

    assert user_file.read_text() == (
        "Important research notes"
    )

    discard_quarantine(result)

    assert user_file.exists()


def test_completion_metadata_not_moved(tmp_path):

    for name in (
        ".done",
        ".cache.json",
        "provenance.json",
    ):

        (tmp_path / name).touch()

    quarantine_outputs(
        "qc",
        tmp_path,
    )

    assert (tmp_path / ".done").exists()

    assert (tmp_path / ".cache.json").exists()

    assert (tmp_path / "provenance.json").exists()


def test_discard_quarantine(tmp_path):

    (tmp_path / "stats.json").touch()

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    directory = result.directory

    assert directory.exists()

    discard_quarantine(result)

    assert not directory.exists()


def test_empty_quarantine_discard():

    discard_quarantine(
        OutputQuarantine()
    )


def test_discard_preserves_unknown_quarantine_file(tmp_path):

    (tmp_path / "stats.json").touch()

    result = quarantine_outputs(
        "qc",
        tmp_path,
    )

    extra = result.directory / "user-note.txt"

    extra.write_text("keep")

    discard_quarantine(result)

    assert extra.exists()

    assert extra.read_text() == "keep"


def test_symbolic_link_rejected(tmp_path):

    target = tmp_path / "important.txt"

    target.write_text("do not modify")

    symlink = tmp_path / "reads.qc.fastq.gz"

    symlink.symlink_to(target)

    with pytest.raises(
        OutputManagementError,
        match="Symbolic link",
    ):

        quarantine_outputs(
            "qc",
            tmp_path,
        )

    assert target.read_text() == (
        "do not modify"
    )

    assert symlink.is_symlink()


def test_broken_symbolic_link_rejected(tmp_path):

    symlink = tmp_path / "stats.json"

    symlink.symlink_to(
        tmp_path / "missing"
    )

    with pytest.raises(
        OutputManagementError,
    ):

        quarantine_outputs(
            "qc",
            tmp_path,
        )


def test_directory_at_output_path_rejected(tmp_path):

    directory = tmp_path / "stats.json"

    directory.mkdir()

    with pytest.raises(
        OutputManagementError,
    ):

        quarantine_outputs(
            "qc",
            tmp_path,
        )

    assert directory.is_dir()


def test_candidates_validated_before_moving(tmp_path):

    valid = tmp_path / "reads.qc.fastq.gz"

    valid.touch()

    invalid = tmp_path / "stats.json"

    invalid.mkdir()

    with pytest.raises(
        OutputManagementError,
    ):

        quarantine_outputs(
            "qc",
            tmp_path,
        )

    assert valid.exists()


def test_quarantine_symbolic_link_rejected(tmp_path):

    external = tmp_path / "external"

    external.mkdir()

    (tmp_path / ".quarantine").symlink_to(
        external,
        target_is_directory=True,
    )

    (tmp_path / "stats.json").touch()

    with pytest.raises(
        OutputManagementError,
    ):

        quarantine_outputs(
            "qc",
            tmp_path,
        )

    assert not list(external.iterdir())


def test_quarantine_excluded_from_provenance(tmp_path):

    output = tmp_path / "reads.qc.fastq.gz"

    output.write_bytes(b"old")

    quarantine_outputs(
        "qc",
        tmp_path,
    )

    output.write_bytes(b"new")

    assert output_files(tmp_path) == [
        output
    ]


# ============================================================
# CLASSIFY OUTPUT OWNERSHIP
# ============================================================

def test_classify_owned_outputs(tmp_path):

    assert owned_output_paths(
        "classify",
        tmp_path,
    ) == (
        tmp_path / "taxonomy.tsv",
        tmp_path / "diamond.tsv",
    )


def test_classify_has_no_owned_directories(tmp_path):

    from plantvirome.output_management import owned_directory_paths

    assert owned_directory_paths(
        "classify",
        tmp_path,
    ) == ()


def test_classify_transaction_metadata_not_owned(tmp_path):

    names = {
        path.name
        for path in owned_output_paths(
            "classify",
            tmp_path,
        )
    }

    assert names.isdisjoint({
        ".done",
        ".cache.json",
        ".execution.lock",
        "provenance.json",
        ".provenance",
    })
