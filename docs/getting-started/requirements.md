# Requirements

## Platform and input data

The Python package declares Python >=3.10. The development Conda environment selects Python 3.12. The stable release was tested on Linux x86_64 with Python 3.12.16 (74 passed, one optional Medaka test skipped). This is not a claim that every Python version or macOS architecture has been tested.

Inputs are basecalled Nanopore FASTQ or FASTQ.gz files, or a directory containing reads. Raw POD5/FAST5 files require basecalling upstream. Demultiplex samples before analysis. Host and nucleotide reference panels are supplied as FASTA files; use uncompressed FASTA for host references.

## External software

The following versions are pinned in `environment.yml` on the 0.1.3 development branch. They describe the selected environment, not minimum supported versions.

| Tool / Conda package | Version | Role |
|---|---|---|
| minimap2 | 2.31 | Alignment, host depletion and nucleotide comparison |
| chopper | 0.15.0 | Read filtering |
| porechop_abi | 0.5.1 | Adapter trimming when enabled |
| tidehunter (`TideHunter`) | 1.5.6 | Tandem repeat detection and unit consensus |
| diamond | 2.2.9 | Protein-based classification and viral read selection |
| taxonkit | 0.20.0 | Taxonomic lineage operations |
| flye | 2.9.7 | Alternative de novo assembly method |
| racon | 1.5.0 | Consensus polishing when enabled |

Python dependencies are `typer`, `pydantic`, `pyyaml`, `numpy`, `scipy` and `pyrodigal-gv`. They are installed with the Python distribution. Pytest is available in the `dev` extra.

Medaka is optional and not installed by the standard environment. If enabled, choose a model compatible with the actual basecaller and make its executable and required companion tools available. CheckV is also optional; it needs its own database and installation. Neither is needed for the basic quick start.

## Verify the executable paths

```bash
for tool in minimap2 chopper porechop_abi TideHunter diamond taxonkit flye racon; do
    if path=$(command -v "$tool"); then
        printf '%-16s %s\n' "$tool" "$path"
    else
        printf '%-16s MISSING\n' "$tool"
    fi
done
```

For Conda-based validation, prefer executables from `$CONDA_PREFIX/bin` rather than unrelated system installations. This check only verifies discoverability, not functional compatibility.

## Resources

A starting allocation for a small pilot is 4 CPU threads and 16 GB RAM, matching the default Slurm resource settings. These are not measured minimum requirements. The default Slurm time limit is four hours; actual runtime depends on read volume, host reference size and assembly method.

Flye can consume substantial memory and time on deep redundant RCA libraries. Its default input cap is 20 million bases; reducing input may lose rare viruses. Polishing has a separate default cap of 50 million bases. Allocate sufficient disk space for input reads, intermediate files, databases and results; estimate from a pilot before scaling to a cohort.

## Reproducibility checklist

Record the PlantVirome version and Git revision, external tool versions, basecalling model, input checksums, configuration YAML, reference accessions and database provenance. Preserve negative control identities and the distinction between raw, QC-filtered and host-depleted reads.
