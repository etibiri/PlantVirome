# Installation

!!! note "Release availability"
    The tagged checkout and PyPI examples apply once version 0.1.3 is published on each service. Check [GitHub releases](https://github.com/etibiri/PlantVirome/releases) and [PyPI](https://pypi.org/project/plantvirome/) for availability.

PlantVirome consists of a Python package and external bioinformatics executables. Installing the Python package alone is insufficient for a complete analysis.

## Recommended: install from a tagged source release

Install Miniforge or another Conda distribution with Mamba available, then run:

```bash
git clone https://github.com/etibiri/PlantVirome.git
cd PlantVirome
git checkout --detach v0.1.3
mamba env create -f environment.yml
conda activate plantvirome
```

The environment installs external tools and the Python package in editable mode. Keep the checkout in place. The environment sets `PYTHONNOUSERSITE=1` to isolate the installation from user packages.

## Install the published Python package

If you already have the external tools, use a dedicated environment:

```bash
conda create -n plantvirome-pypi python=3.12 pip -y
conda env config vars set -n plantvirome-pypi PYTHONNOUSERSITE=1
conda activate plantvirome-pypi
python -m pip install plantvirome==0.1.3
```

Install the external tools listed in [Requirements](requirements.md) before running a workflow. See [PyPI](https://pypi.org/project/plantvirome/) for released distributions.

## Development installation

```bash
git clone --branch main https://github.com/etibiri/PlantVirome.git PlantVirome-dev
cd PlantVirome-dev
mamba env create -n plantvirome-dev -f environment.yml
conda activate plantvirome-dev
python -m pip install -e '.[dev]'
python -m pytest tests/ -v -ra
```

The environment file pins external tools and sets `PYTHONNOUSERSITE=1`. Record the exact commit for any development checkout.

## Containers

The repository ships Docker and Apptainer recipes. From the desired tagged checkout:

=== "Docker"

    ```bash
    docker build -f containers/Dockerfile -t plantvirome .
    docker run --rm plantvirome version
    ```

=== "Apptainer"

    Build the Docker image above first. On a machine with access to that local Docker daemon:

    ```bash
    apptainer build plantvirome.sif containers/plantvirome.def
    apptainer run plantvirome.sif version
    ```

Mount or bind your input, reference and output directories when running analyses. Paths in YAML must resolve **inside** the container. Container build and execution also depend on platform and local permissions. The supplied recipes do not establish that all architectures are supported.

## Verify installation

```bash
plantvirome version
plantvirome --help
python -m pip check
ls -lh "$(plantvirome presets)"
```

For version 0.1.3, expect `0.1.3` and three YAML presets: `default.yaml`, `begomovirus.yaml`, `slurm.yaml`.

!!! note "Version flags"
    Version 0.1.3 also accepts `plantvirome --version` and `plantvirome -V`.

Continue to [Requirements](requirements.md) and [Databases](databases.md).
