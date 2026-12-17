"""Regression tests for collaborative Slurm hardening."""

import shlex

import pytest

from plantvirome.config import Config

from plantvirome.slurm import (
    render,
    write_scripts,
)


def test_slurm_valid_sample_and_shell_arguments(tmp_path):

    cfg = Config()

    config = tmp_path / "project config.yaml"

    output = tmp_path / "project output"

    logdir = tmp_path / "logs"

    script = render(
        cfg,
        "qc",
        "sample-01_A",
        config,
        output,
        logdir,
    )

    arguments = shlex.split(
        script.splitlines()[-1]
    )

    assert arguments[:2] == [
        "plantvirome",
        "qc",
    ]

    assert arguments[
        arguments.index("--config") + 1
    ] == str(config)

    assert arguments[
        arguments.index("--outdir") + 1
    ] == str(output)

    assert arguments[
        arguments.index("--sample") + 1
    ] == "sample-01_A"


@pytest.mark.parametrize(
    "sample",
    [
        "",
        ".",
        "..",
        "../sample",
        "sample/name",
        "sample\\name",
        "sample name",
        "sample\nname",
        "sample\tname",
    ],
)
def test_slurm_invalid_sample_rejected(
    tmp_path,
    sample,
):

    with pytest.raises(ValueError):

        write_scripts(
            Config(),
            [sample],
            ["qc"],
            tmp_path / "config.yaml",
            tmp_path / "output",
        )


def test_slurm_direct_render_validates_sample(tmp_path):

    with pytest.raises(ValueError):

        render(
            Config(),
            "qc",
            "sample\ninvalid",
            tmp_path / "config.yaml",
            tmp_path / "out",
            tmp_path / "logs",
        )


def test_slurm_duplicate_samples_rejected(tmp_path):

    with pytest.raises(ValueError):

        write_scripts(
            Config(),
            ["sample01", "sample01"],
            ["qc"],
            tmp_path / "config.yaml",
            tmp_path / "output",
        )


def test_slurm_control_character_in_log_path(tmp_path):

    with pytest.raises(ValueError):

        render(
            Config(),
            "qc",
            "sample01",
            tmp_path / "config.yaml",
            tmp_path / "output",
            tmp_path / "logs\ninvalid",
        )


def test_slurm_unknown_step_rejected(tmp_path):

    with pytest.raises(ValueError):

        write_scripts(
            Config(),
            ["sample01"],
            ["unknown_step"],
            tmp_path / "config.yaml",
            tmp_path / "output",
        )
