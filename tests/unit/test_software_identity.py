"""Tests for computational software identity."""

import hashlib
import os

import pytest

from plantvirome.config import Config

from plantvirome.software_identity import (
    SOFTWARE_IDENTITY_SCHEMA_VERSION,
    SoftwareIdentityError,
    build_software_identity,
    executable_identity,
    external_tool_identity,
    file_sha256,
    package_root,
    python_dependency_versions,
    python_identity,
    software_digest,
    source_digest,
    source_manifest,
)


# ============================================================
# FILE HASHING
# ============================================================

def test_file_sha256(tmp_path):

    path = tmp_path / "tool"

    path.write_bytes(b"plantvirome")

    expected = hashlib.sha256(
        b"plantvirome"
    ).hexdigest()

    assert file_sha256(path) == expected


def test_missing_file_rejected(tmp_path):

    with pytest.raises(SoftwareIdentityError):

        file_sha256(
            tmp_path / "missing"
        )


def test_directory_rejected(tmp_path):

    with pytest.raises(SoftwareIdentityError):

        file_sha256(tmp_path)


def test_empty_file_hash(tmp_path):

    path = tmp_path / "empty"

    path.touch()

    assert file_sha256(path) == (
        hashlib.sha256(b"").hexdigest()
    )


def test_same_size_content_change(tmp_path):

    path = tmp_path / "source.py"

    path.write_text("x = 1")

    first = file_sha256(path)

    stat = path.stat()

    path.write_text("x = 2")

    os.utime(
        path,
        ns=(
            stat.st_atime_ns,
            stat.st_mtime_ns,
        ),
    )

    second = file_sha256(path)

    assert first != second


# ============================================================
# SOURCE MANIFEST
# ============================================================

def test_package_root_exists():

    assert package_root().is_dir()

    assert (
        package_root() / "__init__.py"
    ).is_file()


def test_source_manifest(tmp_path):

    (tmp_path / "a.py").write_text(
        "x = 1"
    )

    (tmp_path / "b.py").write_text(
        "x = 2"
    )

    rows = source_manifest(tmp_path)

    assert len(rows) == 2

    assert [
        row["relative_path"]
        for row in rows
    ] == [
        "a.py",
        "b.py",
    ]


def test_nested_source_files(tmp_path):

    steps = tmp_path / "steps"

    steps.mkdir()

    (steps / "qc.py").write_text(
        "def qc(): pass"
    )

    rows = source_manifest(tmp_path)

    assert (
        rows[0]["relative_path"]
        == "steps/qc.py"
    )


def test_non_python_files_excluded(tmp_path):

    (tmp_path / "main.py").touch()

    (tmp_path / "README.md").touch()

    (tmp_path / "data.txt").touch()

    rows = source_manifest(tmp_path)

    assert len(rows) == 1


def test_pycache_excluded(tmp_path):

    (tmp_path / "main.py").touch()

    cache = tmp_path / "__pycache__"

    cache.mkdir()

    (cache / "ignored.py").touch()

    assert len(
        source_manifest(tmp_path)
    ) == 1


def test_empty_source_directory_rejected(tmp_path):

    with pytest.raises(SoftwareIdentityError):

        source_manifest(tmp_path)


def test_missing_source_directory(tmp_path):

    with pytest.raises(SoftwareIdentityError):

        source_manifest(
            tmp_path / "missing"
        )


def test_source_symlink_rejected(tmp_path):

    target = tmp_path / "target.txt"

    target.write_text("x = 1")

    (tmp_path / "main.py").symlink_to(target)

    with pytest.raises(SoftwareIdentityError):

        source_manifest(tmp_path)


def test_source_digest_deterministic(tmp_path):

    (tmp_path / "main.py").write_text(
        "x = 1"
    )

    assert (
        source_digest(tmp_path)
        == source_digest(tmp_path)
    )


def test_source_change_invalidates_digest(tmp_path):

    path = tmp_path / "main.py"

    path.write_text("x = 1")

    before = source_digest(tmp_path)

    path.write_text("x = 2")

    after = source_digest(tmp_path)

    assert before != after


def test_added_source_file_invalidates_digest(tmp_path):

    (tmp_path / "main.py").touch()

    before = source_digest(tmp_path)

    (tmp_path / "new.py").touch()

    after = source_digest(tmp_path)

    assert before != after


def test_deleted_source_file_invalidates_digest(tmp_path):

    (tmp_path / "main.py").touch()

    extra = tmp_path / "extra.py"

    extra.touch()

    before = source_digest(tmp_path)

    extra.unlink()

    after = source_digest(tmp_path)

    assert before != after


def test_installation_path_independence(tmp_path):

    first = tmp_path / "installation-A"

    second = tmp_path / "installation-B"

    first.mkdir()

    second.mkdir()

    for directory in (first, second):

        (directory / "main.py").write_text(
            "x = 1"
        )

    assert (
        source_digest(first)
        == source_digest(second)
    )


def test_source_mtime_independence(tmp_path):

    path = tmp_path / "main.py"

    path.write_text("x = 1")

    before = source_digest(tmp_path)

    stat = path.stat()

    os.utime(
        path,
        ns=(
            stat.st_atime_ns,
            stat.st_mtime_ns + 1000000000,
        ),
    )

    assert (
        source_digest(tmp_path)
        == before
    )


# ============================================================
# PYTHON ENVIRONMENT
# ============================================================

def test_python_dependency_versions():

    versions = python_dependency_versions()

    assert "numpy" in versions

    assert "pydantic" in versions

    assert "scipy" in versions


def test_python_identity():

    identity = python_identity()

    assert identity["version"]

    assert identity["implementation"]

    assert identity["machine"]

    assert "dependencies" in identity


# ============================================================
# EXECUTABLE IDENTITY
# ============================================================

def test_missing_executable(monkeypatch):

    monkeypatch.setattr(
        "plantvirome.software_identity.shutil.which",
        lambda name: None,
    )

    with pytest.raises(
        SoftwareIdentityError,
        match="Required executable not found",
    ):

        executable_identity("chopper")


def mock_executable(monkeypatch, path):

    monkeypatch.setattr(
        "plantvirome.software_identity.shutil.which",
        lambda name: str(path),
    )

    monkeypatch.setattr(
        "plantvirome.software_identity.probe",
        lambda name, required: {
            "status": "PASS",
            "version": "1.0.0",
            "path": str(path),
        },
    )


def test_executable_identity(tmp_path, monkeypatch):

    path = tmp_path / "chopper"

    path.write_bytes(b"synthetic-executable")

    mock_executable(
        monkeypatch,
        path,
    )

    identity = executable_identity("chopper")

    assert identity["name"] == "chopper"

    assert identity["version"] == "1.0.0"

    assert "sha256" in identity

    assert "path" not in identity


def test_executable_content_change(tmp_path, monkeypatch):

    path = tmp_path / "chopper"

    path.write_bytes(b"version-A")

    mock_executable(
        monkeypatch,
        path,
    )

    before = executable_identity("chopper")

    path.write_bytes(b"version-B")

    after = executable_identity("chopper")

    assert before != after


def test_executable_path_independence(
    tmp_path,
    monkeypatch,
):

    first = tmp_path / "tool-A"

    second = tmp_path / "tool-B"

    first.write_bytes(b"identical-tool")

    second.write_bytes(b"identical-tool")

    mock_executable(monkeypatch, first)

    before = executable_identity("chopper")

    mock_executable(monkeypatch, second)

    after = executable_identity("chopper")

    assert before == after


def test_executable_probe_failure(
    tmp_path,
    monkeypatch,
):

    path = tmp_path / "tool"

    path.touch()

    mock_executable(monkeypatch, path)

    monkeypatch.setattr(
        "plantvirome.software_identity.probe",
        lambda name, required: {
            "status": "FAIL",
            "version": None,
        },
    )

    with pytest.raises(SoftwareIdentityError):

        executable_identity("chopper")


# ============================================================
# CONDITIONAL TOOL SELECTION
# ============================================================

def test_qc_tool_selection(monkeypatch):

    cfg = Config()

    cfg.qc.trim_adapters = False

    monkeypatch.setattr(
        "plantvirome.software_identity.executable_identity",
        lambda name: {"name": name},
    )

    tools = external_tool_identity(
        "qc",
        cfg,
    )

    assert set(tools) == {
        "chopper",
    }


def test_qc_trimming_tool_selection(monkeypatch):

    cfg = Config()

    cfg.qc.trim_adapters = True

    monkeypatch.setattr(
        "plantvirome.software_identity.executable_identity",
        lambda name: {"name": name},
    )

    tools = external_tool_identity(
        "qc",
        cfg,
    )

    assert set(tools) == {
        "chopper",
        "porechop_abi",
    }


def test_unconfigured_species_has_no_tools():

    cfg = Config()

    assert external_tool_identity(
        "species",
        cfg,
    ) == {}


def test_hostdeplete_without_reference_has_no_tools():

    cfg = Config()

    assert external_tool_identity(
        "hostdeplete",
        cfg,
    ) == {}


def test_classification_tool_selection(monkeypatch):

    cfg = Config()

    monkeypatch.setattr(
        "plantvirome.software_identity.executable_identity",
        lambda name: {"name": name},
    )

    tools = external_tool_identity(
        "classify",
        cfg,
    )

    assert set(tools) == {
        "diamond",
        "taxonkit",
    }


# ============================================================
# COMPLETE SOFTWARE IDENTITY
# ============================================================

def test_complete_identity_without_tools(tmp_path):

    (tmp_path / "main.py").touch()

    cfg = Config()

    identity = build_software_identity(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    assert (
        identity["schema_version"]
        == SOFTWARE_IDENTITY_SCHEMA_VERSION
    )

    assert (
        identity["plantvirome"]["source_file_count"]
        == 1
    )

    assert identity["external_tools"] == {}

    assert not identity["external_tools_included"]


def test_complete_identity_deterministic(tmp_path):

    (tmp_path / "main.py").touch()

    cfg = Config()

    before = software_digest(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    after = software_digest(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    assert before == after


def test_complete_identity_changes_with_source(tmp_path):

    path = tmp_path / "main.py"

    path.write_text("x = 1")

    cfg = Config()

    before = software_digest(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    path.write_text("x = 2")

    after = software_digest(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    assert before != after


def test_complete_identity_excludes_runtime_metadata(tmp_path):

    (tmp_path / "main.py").touch()

    cfg = Config()

    identity = build_software_identity(
        "qc",
        cfg,
        root=tmp_path,
        include_tools=False,
    )

    assert "hostname" not in identity

    assert "slurm" not in identity

    assert "timestamp" not in identity

    assert "package_root" not in identity
