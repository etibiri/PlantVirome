"""Security and regression tests for owned directory quarantine."""

import os
from pathlib import Path

import pytest

from plantvirome import output_management as om


STEP = "assemble"


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    root = tmp_path / STEP
    root.mkdir()

    monkeypatch.setitem(
        om.OWNED_DIRECTORIES,
        STEP,
        ("flye", "medaka"),
    )

    return root


def create_tree(root, name="flye"):
    directory = root / name

    nested = directory / "intermediate"
    nested.mkdir(parents=True)

    (directory / "assembly.fasta").write_text(
        ">contig1\nACGTACGT\n"
    )

    (nested / "tool.log").write_text(
        "Synthetic scientific output\n"
    )

    return directory


def test_owned_directory_registry(workspace):
    assert om.owned_directory_paths(
        STEP,
        workspace,
    ) == (
        workspace / "flye",
        workspace / "medaka",
    )


def test_missing_owned_directories(workspace):
    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    assert quarantine.directory is None
    assert quarantine.files == ()
    assert quarantine.directories == ()
    assert not (workspace / ".quarantine").exists()


def test_registered_directory_quarantine(workspace):
    original = create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    assert len(quarantine.directories) == 1

    item = quarantine.directories[0]

    assert item.original == original
    assert not original.exists()
    assert item.archived.is_dir()

    assert (
        item.archived / "assembly.fasta"
    ).read_text() == ">contig1\nACGTACGT\n"


def test_nested_directory_content_preserved(workspace):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    assert (
        archived / "intermediate/tool.log"
    ).read_text() == "Synthetic scientific output\n"

    assert (
        om.directory_inventory(archived)
        == quarantine.directories[0].inventory
    )


def test_unregistered_directory_preserved(workspace):
    create_tree(workspace)

    user = create_tree(
        workspace,
        "user_directory",
    )

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    om.discard_quarantine(quarantine)

    assert user.is_dir()
    assert (user / "assembly.fasta").is_file()


def test_directory_cleanup_after_success(workspace):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    om.discard_quarantine(quarantine)

    assert not archived.exists()
    assert not quarantine.directory.exists()


def test_new_scientific_outputs_preserved(workspace):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    current = create_tree(workspace)

    output = current / "new.fasta"
    output.write_text(">new\nTTTT\n")

    om.discard_quarantine(quarantine)

    assert output.read_text() == ">new\nTTTT\n"
    assert current.is_dir()


def test_regular_file_at_directory_path_rejected(workspace):
    path = workspace / "flye"
    path.write_text("Not a directory")

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert path.read_text() == "Not a directory"


def test_directory_symlink_rejected(workspace, tmp_path):
    external = tmp_path / "external"
    external.mkdir()

    sentinel = external / "sentinel.txt"
    sentinel.write_text("Preserve")

    link = workspace / "flye"
    link.symlink_to(external, target_is_directory=True)

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert link.is_symlink()
    assert sentinel.read_text() == "Preserve"


@pytest.mark.parametrize("broken", [False, True])
def test_nested_symlink_rejected(
    workspace,
    tmp_path,
    broken,
):
    directory = create_tree(workspace)

    target = tmp_path / "external.txt"

    if not broken:
        target.write_text("External data")

    link = directory / "nested-link"
    link.symlink_to(target)

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert directory.is_dir()
    assert link.is_symlink()

    if not broken:
        assert target.read_text() == "External data"


@pytest.mark.skipif(
    not hasattr(os, "mkfifo"),
    reason="FIFO unavailable on this platform",
)
def test_special_file_in_directory_rejected(workspace):
    directory = create_tree(workspace)

    fifo = directory / "special.fifo"

    os.mkfifo(fifo)

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert directory.is_dir()
    assert fifo.exists()


def test_overlapping_ownership_rejected(
    workspace,
    monkeypatch,
):
    directory = create_tree(workspace)

    monkeypatch.setitem(
        om.OWNED_OUTPUTS,
        STEP,
        ("flye/assembly.fasta",),
    )

    with pytest.raises(
        om.OutputManagementError,
        match="Overlapping",
    ):
        om.quarantine_outputs(STEP, workspace)

    assert directory.is_dir()


def test_duplicate_ownership_rejected(
    workspace,
    monkeypatch,
):
    directory = create_tree(workspace)

    monkeypatch.setitem(
        om.OWNED_DIRECTORIES,
        STEP,
        ("flye", "flye"),
    )

    with pytest.raises(
        om.OutputManagementError,
        match="Overlapping",
    ):
        om.quarantine_outputs(STEP, workspace)

    assert directory.is_dir()


def test_all_candidates_validated_before_move(
    workspace,
    monkeypatch,
):
    first = create_tree(workspace)

    second = workspace / "medaka"
    second.write_text("Invalid directory")

    output = workspace / "contigs.fasta"
    output.write_text(">c1\nACGT\n")

    monkeypatch.setitem(
        om.OWNED_OUTPUTS,
        STEP,
        ("contigs.fasta",),
    )

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert first.is_dir()
    assert second.is_file()
    assert output.is_file()
    assert not (workspace / ".quarantine").exists()


def test_mixed_files_and_directories(
    workspace,
    monkeypatch,
):
    create_tree(workspace)
    create_tree(workspace, "medaka")

    output = workspace / "contigs.fasta"
    output.write_text(">c1\nACGT\n")

    monkeypatch.setitem(
        om.OWNED_OUTPUTS,
        STEP,
        ("contigs.fasta",),
    )

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    assert len(quarantine.files) == 1
    assert len(quarantine.directories) == 2

    assert not output.exists()
    assert not (workspace / "flye").exists()
    assert not (workspace / "medaka").exists()

    assert quarantine.files[0].archived.is_file()

    assert all(
        item.archived.is_dir()
        for item in quarantine.directories
    )

    om.discard_quarantine(quarantine)

    assert not quarantine.directory.exists()


@pytest.mark.parametrize(
    "mutation",
    ["addition", "modification", "deletion"],
)
def test_directory_inventory_change_blocks_cleanup(
    workspace,
    mutation,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    target = archived / "assembly.fasta"

    if mutation == "addition":
        (archived / "unexpected.txt").write_text(
            "Preserve unexpected data"
        )

    elif mutation == "modification":
        target.write_text(">changed\nAAAAAAAAAAAA\n")

    elif mutation == "deletion":
        target.unlink()

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert archived.is_dir()
    assert quarantine.directory.is_dir()

    if mutation == "addition":
        assert (
            archived / "unexpected.txt"
        ).read_text() == "Preserve unexpected data"

    elif mutation == "modification":
        assert target.read_text() == (
            ">changed\nAAAAAAAAAAAA\n"
        )


def test_quarantined_directory_replacement_rejected(
    workspace,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    displaced = archived.with_name(
        "original-displaced"
    )

    archived.rename(displaced)

    archived.mkdir()

    replacement = archived / "replacement.txt"
    replacement.write_text("Replacement data")

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert replacement.is_file()
    assert displaced.is_dir()


def test_unknown_quarantine_entry_preserved(workspace):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    unexpected = quarantine.directory / "user.txt"

    unexpected.write_text("Preserve")

    om.discard_quarantine(quarantine)

    assert unexpected.read_text() == "Preserve"
    assert quarantine.directory.is_dir()


def test_previous_attempt_quarantine_preserved(workspace):
    create_tree(workspace)

    previous = om.quarantine_outputs(
        STEP,
        workspace,
    )

    # Simulate a failed transaction: retain previous.
    create_tree(workspace)

    current = om.quarantine_outputs(
        STEP,
        workspace,
    )

    assert previous.directory != current.directory

    om.discard_quarantine(current)

    assert previous.directory.is_dir()

    assert (
        previous.directories[0].archived
        / "assembly.fasta"
    ).is_file()

    assert not current.directory.exists()


def test_partial_rename_failure_preserves_moved_entries(
    workspace,
    monkeypatch,
):
    first = create_tree(workspace)
    second = create_tree(workspace, "medaka")

    real_rename = Path.rename

    def failing_rename(self, target):
        if self == second:
            raise OSError("Injected rename failure")

        return real_rename(self, target)

    monkeypatch.setattr(
        Path,
        "rename",
        failing_rename,
    )

    with pytest.raises(
        om.OutputManagementError,
        match="Cannot quarantine",
    ):
        om.quarantine_outputs(STEP, workspace)

    assert not first.exists()
    assert second.is_dir()

    attempts = list(
        (workspace / ".quarantine").glob("attempt-*")
    )

    assert len(attempts) == 1

    assert (
        attempts[0] / "flye/assembly.fasta"
    ).read_text() == ">contig1\nACGTACGT\n"


def test_unsafe_cleanup_platform_rejected(
    workspace,
    monkeypatch,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    monkeypatch.setattr(
        om,
        "safe_directory_cleanup_supported",
        lambda: False,
    )

    with pytest.raises(
        om.OutputManagementError,
        match="Inventory-bound",
    ):
        om.discard_quarantine(quarantine)

    assert quarantine.directories[0].archived.is_dir()


def test_directory_ownership_outside_step_rejected(
    workspace,
    tmp_path,
    monkeypatch,
):
    external = tmp_path / "external"
    external.mkdir()

    sentinel = external / "sentinel.txt"
    sentinel.write_text("External data")

    monkeypatch.setitem(
        om.OWNED_DIRECTORIES,
        STEP,
        ("../external",),
    )

    with pytest.raises(om.OutputManagementError):
        om.quarantine_outputs(STEP, workspace)

    assert sentinel.read_text() == "External data"


def test_toctou_injection_after_inventory_validation(
    workspace,
    monkeypatch,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived
    injected = archived / "unexpected.txt"

    real_inventory = om.directory_inventory
    calls = 0

    def inventory_with_injection(path):

        nonlocal calls

        observed = real_inventory(path)

        if path == archived:

            calls += 1

            # Injection after the inventory performed
            # inside discard_owned_directory().
            if calls == 3:
                injected.write_text(
                    "Unexpected external data"
                )

        return observed

    monkeypatch.setattr(
        om,
        "directory_inventory",
        inventory_with_injection,
    )

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert calls >= 3
    assert injected.read_text() == (
        "Unexpected external data"
    )


def test_toctou_injection_during_unlink(
    workspace,
    monkeypatch,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived
    injected = archived / "unexpected.txt"

    real_unlink = om.os.unlink
    injected_once = False

    def unlink_with_injection(
        path,
        *args,
        **kwargs,
    ):

        nonlocal injected_once

        if (
            path == "assembly.fasta"
            and kwargs.get("dir_fd") is not None
            and not injected_once
        ):

            injected.write_text(
                "Unexpected concurrent data"
            )

            injected_once = True

        return real_unlink(
            path,
            *args,
            **kwargs,
        )

    monkeypatch.setattr(
        om.os,
        "unlink",
        unlink_with_injection,
    )

    # os.supports_dir_fd contains the original callable.
    monkeypatch.setattr(
        om,
        "safe_directory_cleanup_supported",
        lambda: True,
    )

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert injected_once

    assert injected.read_text() == (
        "Unexpected concurrent data"
    )


def test_nested_toctou_injection_preserved(
    workspace,
    monkeypatch,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    injected = (
        archived
        / "intermediate"
        / "unexpected.txt"
    )

    real_unlink = om.os.unlink
    injected_once = False

    def unlink_with_injection(
        path,
        *args,
        **kwargs,
    ):

        nonlocal injected_once

        if (
            path == "tool.log"
            and kwargs.get("dir_fd") is not None
            and not injected_once
        ):

            injected.write_text(
                "Unexpected nested data"
            )

            injected_once = True

        return real_unlink(
            path,
            *args,
            **kwargs,
        )

    monkeypatch.setattr(
        om.os,
        "unlink",
        unlink_with_injection,
    )

    monkeypatch.setattr(
        om,
        "safe_directory_cleanup_supported",
        lambda: True,
    )

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert injected_once
    assert injected.read_text() == (
        "Unexpected nested data"
    )


def test_archived_file_symlink_substitution_rejected(
    workspace,
    tmp_path,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    external = tmp_path / "external.txt"

    external.write_text("External scientific data")

    target = archived / "assembly.fasta"

    target.unlink()
    target.symlink_to(external)

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert external.read_text() == (
        "External scientific data"
    )

    assert target.is_symlink()


def test_empty_owned_directory_cleanup(workspace):

    directory = workspace / "flye"
    directory.mkdir()

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    assert len(quarantine.directories) == 1

    om.discard_quarantine(quarantine)

    assert not quarantine.directory.exists()


def test_nested_empty_directories_cleanup(workspace):

    (
        workspace
        / "flye"
        / "level1"
        / "level2"
        / "level3"
    ).mkdir(parents=True)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    om.discard_quarantine(quarantine)

    assert not quarantine.directory.exists()


def test_archived_file_identity_replacement_rejected(
    workspace,
):
    create_tree(workspace)

    quarantine = om.quarantine_outputs(
        STEP,
        workspace,
    )

    archived = quarantine.directories[0].archived

    target = archived / "assembly.fasta"

    content = target.read_bytes()
    original_stat = target.stat()

    displaced = archived / "displaced.fasta"

    target.rename(displaced)

    target.write_bytes(content)

    os.utime(
        target,
        ns=(
            original_stat.st_atime_ns,
            original_stat.st_mtime_ns,
        ),
    )

    assert target.stat().st_ino != original_stat.st_ino

    with pytest.raises(om.OutputManagementError):
        om.discard_quarantine(quarantine)

    assert displaced.is_file()
    assert target.read_bytes() == content


def test_assembly_owned_file_registry():
    assert om.OWNED_OUTPUTS["assemble"] == (
        "contigs.fasta",
        "contigs.tsv",
        "contigs.prepolish.fasta",
        "seed.fa",
        "units.fa",
        "seed.paf",
        "flye_contigs.fa",
        "flye_contigs.tsv",
        "viral_reads.tsv",
        "viral_reads.fastq.gz",
        "flye_input.fastq.gz",
        "polish.fa",
        "polish.out.fa",
        "polish.paf",
        "polish_input.fastq.gz",
    )


def test_assembly_owned_directory_registry():
    assert om.OWNED_DIRECTORIES["assemble"] == (
        "flye",
        "medaka",
    )


def test_assembly_complete_owned_output_quarantine(
    tmp_path,
):
    root = tmp_path / "assemble"
    root.mkdir()

    for name in om.OWNED_OUTPUTS["assemble"]:
        (root / name).write_text(
            f"Synthetic output: {name}\n"
        )

    for name in om.OWNED_DIRECTORIES["assemble"]:
        create_tree(root, name)

    quarantine = om.quarantine_outputs(
        "assemble",
        root,
    )

    assert len(quarantine.files) == 15
    assert len(quarantine.directories) == 2

    for item in quarantine.files:

        assert not item.original.exists()

        assert item.archived.read_text() == (
            f"Synthetic output: {item.original.name}\n"
        )

    for item in quarantine.directories:

        assert not item.original.exists()

        assert (
            item.archived / "assembly.fasta"
        ).is_file()

    om.discard_quarantine(quarantine)

    assert not quarantine.directory.exists()


def test_assembly_user_and_metadata_preserved(
    tmp_path,
):
    root = tmp_path / "assemble"
    root.mkdir()

    preserved = {
        "user_notes.txt": "User notes\n",
        ".done": "Completion marker\n",
        ".cache.json": "{}\n",
        "custom_analysis.tsv": "User analysis\n",
    }

    for name, content in preserved.items():
        (root / name).write_text(content)

    custom = root / "user_directory"
    custom.mkdir()

    (custom / "notes.txt").write_text(
        "Preserve this directory"
    )

    create_tree(root, "flye")

    (root / "contigs.fasta").write_text(
        ">old\nACGT\n"
    )

    quarantine = om.quarantine_outputs(
        "assemble",
        root,
    )

    om.discard_quarantine(quarantine)

    for name, content in preserved.items():
        assert (root / name).read_text() == content

    assert (
        custom / "notes.txt"
    ).read_text() == "Preserve this directory"


def test_assembly_obsolete_prepolish_removed(
    tmp_path,
):
    root = tmp_path / "assemble"
    root.mkdir()

    prepolish = root / "contigs.prepolish.fasta"

    prepolish.write_text(">old_prepolish\nACGT\n")

    (root / "contigs.fasta").write_text(
        ">old_final\nACGT\n"
    )

    quarantine = om.quarantine_outputs(
        "assemble",
        root,
    )

    assert not prepolish.exists()

    # Simulate successful recomputation without polishing.
    (root / "contigs.fasta").write_text(
        ">new_final\nTTGG\n"
    )

    (root / "contigs.tsv").write_text(
        "contig\tlength\nnew_final\t4\n"
    )

    om.discard_quarantine(quarantine)

    assert not prepolish.exists()

    assert (
        root / "contigs.fasta"
    ).read_text() == ">new_final\nTTGG\n"

    assert (root / "contigs.tsv").is_file()


def test_historical_ownership_registries_preserved():

    expected = {
        "qc": (
            "reads.qc.fastq.gz",
            "stats.json",
            "raw.fastq.gz",
            "trimmed.fastq.gz",
            "reads.qc.fastq",
        ),
        "hostdeplete": (
            "reads.nonhost.fastq.gz",
            "reads.host.fastq.gz",
            "stats.json",
            "host_panel.fa",
            "host.paf",
        ),
        "rca": (
            "units.fasta",
            "units.flagged.fasta",
            "reads.tsv",
            "stats.json",
            "tidehunter.tsv",
        ),
    }

    for step, names in expected.items():

        assert om.OWNED_OUTPUTS[step] == names

        assert step not in om.OWNED_DIRECTORIES
