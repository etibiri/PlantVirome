"""Tests for PlantVirome version consistency and CLI."""

import re
from importlib.metadata import version

import pytest
from typer.testing import CliRunner

import plantvirome
from plantvirome.cli import app


runner = CliRunner()


def test_runtime_version_matches_package_metadata():
    """Runtime version must match installed package metadata."""

    assert plantvirome.__version__ == version("plantvirome")


def test_version_is_not_unknown():
    """An installed package must expose valid version metadata."""

    assert plantvirome.__version__ != "0+unknown"


@pytest.mark.parametrize(
    "arguments",
    [
        ["version"],
        ["--version"],
        ["-V"],
    ],
)
def test_cli_version(arguments):
    """All supported version commands must report the same version."""

    result = runner.invoke(app, arguments)

    assert result.exit_code == 0
    assert result.output.strip() == plantvirome.__version__


def test_cli_help_contains_version_option():
    """The global help must expose the version option."""

    result = runner.invoke(app, ["--help"])

    assert result.exit_code == 0
    # Rich can insert ANSI styling between the two hyphens.
    help_text = re.sub(r"\x1b\[[0-9;:]*m", "", result.output)
    assert re.search(r"(?<![\w-])--version(?![\w-])", help_text)
