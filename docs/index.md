---
hide:
  - navigation
  - toc
---

<div class="pv-hero" markdown="0">
  <div>
    <div class="pv-kicker">Open-source plant viromics</div>
    <h1>From Nanopore reads to plant viral genomes</h1>
    <p>PlantVirome is a virus-agnostic bioinformatics pipeline for the discovery, reconstruction and characterization of plant viral genomes from RCA–Nanopore sequencing data.</p>
    <div class="pv-actions">
      <a href="pipeline/overview/">Explore the pipeline</a>
      <a href="https://github.com/etibiri/PlantVirome">Source code</a>
    </div>
  </div>
  <img src="assets/logo.svg" alt="PlantVirome logo" width="128" height="128">
</div>

## Built for circular DNA viromics

<div class="pv-grid" markdown="0">
  <article class="pv-card"><div class="pv-label">01 / Reconstruction</div><h3>RCA-aware assembly</h3><p>Detect tandem repeats and reconstruct viral genome consensuses using unit-based or Flye-based assembly.</p></article>
  <article class="pv-card"><div class="pv-label">02 / Discovery</div><h3>Taxonomic characterization</h3><p>Combine protein-based classification with optional nucleotide reference comparisons and satellite screening.</p></article>
  <article class="pv-card"><div class="pv-label">03 / Ecology</div><h3>Virome profiling</h3><p>Assess read support, semi-quantitative abundance and cohort-level viral diversity.</p></article>
  <article class="pv-card"><div class="pv-label">04 / Reproducibility</div><h3>From workstation to HPC</h3><p>Use YAML configurations, resumable steps, container recipes and Slurm execution.</p></article>
</div>

## Workflow at a glance

<div class="pv-flow" markdown="0"><span>Nanopore reads</span><b>→</b><span>QC &amp; host depletion</span><b>→</b><span>Genome assembly</span><b>→</b><span>Characterization</span><b>→</b><span>Reports &amp; submission files</span></div>

Explore the [pipeline overview](pipeline/overview.md) for the complete workflow.

## Get started

[Explore the user guide](user-guide/overview.md) for project configuration, assembly strategies, batch analysis and HPC execution.

[Read the installation guide](getting-started/installation.md) · [Run your first analysis](getting-started/quickstart.md)

For a complete source-based installation, including external bioinformatics tools:

```bash
git clone https://github.com/etibiri/PlantVirome.git
cd PlantVirome
mamba env create -f environment.yml
conda activate plantvirome
plantvirome --help
```

The Python package is also available through [PyPI](https://pypi.org/project/plantvirome/):

```bash
python -m pip install plantvirome
```

!!! note "External dependencies"
    Installing the Python package alone does not install all external bioinformatics tools.

## Scientific scope

PlantVirome is designed around RCA-enriched long-read datasets. It is not an unbiased census of all plant viruses. Amplification bias, closely related variants and chimeric molecules can affect reconstruction and abundance estimates. Candidate novel genomes and taxonomic assignments require independent validation against appropriate criteria.

## Project information

Developed by [Ezechiel B. Tibiri](https://orcid.org/0000-0002-0417-1961). Distributed under the MIT License.

When citing PlantVirome, report the software version and, for untagged builds, the full Git commit SHA. The repository includes machine-readable citation metadata in `CITATION.cff` for version 0.1.3.

[GitHub repository](https://github.com/etibiri/PlantVirome) · [PyPI package](https://pypi.org/project/plantvirome/) · [Report an issue](https://github.com/etibiri/PlantVirome/issues)
