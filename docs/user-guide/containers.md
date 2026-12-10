# Containers

The repository provides `containers/Dockerfile` and `containers/plantvirome.def`. The Docker image builds the Conda environment and installs PlantVirome from the source checkout; the Apptainer recipe uses the locally built Docker image. The image version therefore follows the checked-out source, not necessarily the latest PyPI release.

## Docker

From the software repository root:

```bash
docker build -f containers/Dockerfile -t plantvirome .
docker run --rm plantvirome version
```

From the analysis project root (not the software repository):

```bash
docker run --rm -v "$PWD:/work" -w /work \
  --user "$(id -u):$(id -g)" -e PYTHONNOUSERSITE=1 \
  plantvirome run --config config.yaml --outdir results \
  --sample S01 --reads reads/S01/ --threads 8
```

The Docker entrypoint is `plantvirome`, so append the subcommand directly. The example assumes all paths in the configuration resolve beneath `/work`. For other paths, bind-mount them explicitly and use container-visible paths. Check permissions on output directories; avoid broad privileged mounts. If an arbitrary UID causes a tool-specific home or cache error, configure an appropriate writable home rather than running privileged.

## Apptainer

After building the Docker image, from the software checkout:

```bash
apptainer build plantvirome.sif containers/plantvirome.def
apptainer run plantvirome.sif version
```

This recipe requires access to the Docker daemon during build; cluster policies may require building elsewhere and transferring the SIF. For execution from the project root:

```bash
apptainer run --cleanenv --bind "$PWD:/work" --pwd /work \
  /path/to/plantvirome.sif run --config config.yaml --outdir results \
  --sample S01 --reads reads/S01/ --threads 8
```

Check executable discovery inside the image and bind paths before submitting large jobs. The provided Slurm generator calls `plantvirome` directly; to use a container, configure a site-specific executable wrapper or adapt generated scripts before submission using your scheduler workflow.

## Reproducibility

Record the Git commit, image ID/digest or SIF checksum and database provenance. Containers isolate dependencies but do not freeze external databases or all transitive Conda packages automatically. The supplied recipes were inspected, not rebuilt for this guide; verify on your platform.
