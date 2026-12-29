"""Read the documentation version from the checkout used to build the site."""

from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib


def on_config(config):
    project = Path(config.config_file_path).with_name("pyproject.toml")
    with project.open("rb") as stream:
        version = tomllib.load(stream)["project"]["version"]
    if not isinstance(version, str) or not version.strip():
        raise ValueError("Missing project version in pyproject.toml")
    config.extra["docs_version"] = version
    return config
