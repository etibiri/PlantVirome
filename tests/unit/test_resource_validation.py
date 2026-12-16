"""Minimal structural integrity of scientific reference resources."""

import pytest

from plantvirome.resource_validation import (
    ResourceValidationError,
    validate_classify_resources,
    validate_reference_file,
    validate_taxdump,
)


@pytest.fixture
def references(tmp_path):
    database = tmp_path / "viral.dmnd"
    database.write_bytes(b"synthetic-diamond-fixture")

    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()

    (taxdump / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\t\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\t\t|\n"
    )

    (taxdump / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tViruses\t|\t\t|\tscientific name\t|\n"
    )

    (taxdump / "merged.dmp").touch()
    (taxdump / "delnodes.dmp").touch()

    return database, taxdump


def test_valid_resources(references):
    validate_classify_resources(*references)


@pytest.mark.parametrize(
    "filename",
    ["nodes.dmp", "names.dmp"],
)
@pytest.mark.parametrize(
    "operation",
    ["missing", "empty", "malformed"],
)
def test_invalid_required_taxdump_member(
    references,
    filename,
    operation,
):
    _, taxdump = references

    path = taxdump / filename

    if operation == "missing":
        path.unlink()

    elif operation == "empty":
        path.write_bytes(b"")

    else:
        path.write_text("invalid taxonomy record\n")

    with pytest.raises(ResourceValidationError):
        validate_taxdump(taxdump)


@pytest.mark.parametrize(
    "filename",
    ["merged.dmp", "delnodes.dmp"],
)
def test_optional_taxdump_member_may_be_missing(
    references,
    filename,
):
    _, taxdump = references

    (taxdump / filename).unlink()

    validate_taxdump(taxdump)


@pytest.mark.parametrize(
    "filename",
    ["merged.dmp", "delnodes.dmp"],
)
def test_optional_taxdump_member_may_be_empty(
    references,
    filename,
):
    _, taxdump = references

    assert (taxdump / filename).stat().st_size == 0

    validate_taxdump(taxdump)


@pytest.mark.parametrize(
    "filename",
    ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"],
)
def test_taxdump_member_must_be_regular_file(
    references,
    filename,
):
    _, taxdump = references

    path = taxdump / filename

    path.unlink()
    path.mkdir()

    with pytest.raises(
        ResourceValidationError,
        match="Not a regular file",
    ):
        validate_taxdump(taxdump)


def test_missing_diamond_database(references):
    database, taxdump = references

    database.unlink()

    with pytest.raises(ResourceValidationError):
        validate_classify_resources(database, taxdump)


def test_empty_diamond_database(references):
    database, taxdump = references

    database.write_bytes(b"")

    with pytest.raises(
        ResourceValidationError,
        match="Empty required file",
    ):
        validate_classify_resources(database, taxdump)


def test_diamond_database_cannot_be_directory(references):
    database, taxdump = references

    database.unlink()
    database.mkdir()

    with pytest.raises(
        ResourceValidationError,
        match="Not a regular file",
    ):
        validate_classify_resources(database, taxdump)


def test_invalid_root_parent(references):
    _, taxdump = references

    (taxdump / "nodes.dmp").write_text(
        "1\t|\t2\t|\tno rank\t|\t\t|\n"
    )

    with pytest.raises(
        ResourceValidationError,
        match="Invalid parent of root",
    ):
        validate_taxdump(taxdump)


def test_missing_root_rank(references):
    _, taxdump = references

    (taxdump / "nodes.dmp").write_text(
        "1\t|\t1\t|\t\t|\t\t|\n"
    )

    with pytest.raises(
        ResourceValidationError,
        match="Missing root rank",
    ):
        validate_taxdump(taxdump)


def test_root_name_requires_scientific_name(references):
    _, taxdump = references

    (taxdump / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tsynonym\t|\n"
    )

    with pytest.raises(
        ResourceValidationError,
        match="Scientific name for root",
    ):
        validate_taxdump(taxdump)


def test_valid_resource_symlink(tmp_path):
    target = tmp_path / "target"
    target.write_bytes(b"reference")

    link = tmp_path / "link"
    link.symlink_to(target)

    validate_reference_file(link)


def test_broken_resource_symlink(tmp_path):
    link = tmp_path / "link"
    link.symlink_to(tmp_path / "missing")

    with pytest.raises(ResourceValidationError):
        validate_reference_file(link)


def test_missing_taxdump_directory(tmp_path):
    with pytest.raises(
        ResourceValidationError,
        match="Taxdump is not an accessible directory",
    ):
        validate_taxdump(tmp_path / "missing")


def test_broken_optional_member_symlink(references):
    _, taxdump = references

    path = taxdump / "merged.dmp"

    path.unlink()
    path.symlink_to(taxdump / "missing")

    with pytest.raises(ResourceValidationError):
        validate_taxdump(taxdump)


def test_empty_file_explicitly_allowed(tmp_path):
    path = tmp_path / "empty"

    path.touch()

    validate_reference_file(path, allow_empty=True)


# ============================================================
# CONFIGURATION INTEGRATION
# ============================================================

def test_config_accepts_valid_classify_resources(references):

    from plantvirome.config import Config, check_config_paths

    database, taxdump = references

    cfg = Config(databases={
        "viral_protein": database,
        "taxdump": taxdump,
    })

    assert check_config_paths(cfg, ["classify"]) == []


def test_config_accepts_missing_optional_taxdump_members(
    references,
):

    from plantvirome.config import Config, check_config_paths

    database, taxdump = references

    (taxdump / "merged.dmp").unlink()
    (taxdump / "delnodes.dmp").unlink()

    cfg = Config(databases={
        "viral_protein": database,
        "taxdump": taxdump,
    })

    assert check_config_paths(cfg, ["classify"]) == []


@pytest.mark.parametrize(
    "filename",
    ["nodes.dmp", "names.dmp"],
)
def test_config_rejects_malformed_taxdump(
    references,
    filename,
):

    from plantvirome.config import Config, check_config_paths

    database, taxdump = references

    (taxdump / filename).write_text(
        "invalid taxonomy record\n"
    )

    cfg = Config(databases={
        "viral_protein": database,
        "taxdump": taxdump,
    })

    errors = check_config_paths(cfg, ["classify"])

    assert any(
        "databases.taxdump" in error
        and filename in error
        for error in errors
    )


def test_config_rejects_empty_diamond_database(references):

    from plantvirome.config import Config, check_config_paths

    database, taxdump = references

    database.write_bytes(b"")

    cfg = Config(databases={
        "viral_protein": database,
        "taxdump": taxdump,
    })

    errors = check_config_paths(cfg, ["classify"])

    assert any(
        "databases.viral_protein" in error
        and "Empty required file" in error
        for error in errors
    )
