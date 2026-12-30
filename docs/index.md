---
hide:
  - navigation
  - toc
---

<div class="pv-hero" markdown="0">
  <div>
    <div class="pv-kicker">Documentation</div>
    <h1>PlantVirome</h1>
    <p>PlantVirome is a virus-agnostic bioinformatics pipeline for the discovery, reconstruction and characterization of plant viral genomes from RCA–Nanopore sequencing data.</p>
    <div class="pv-actions">
      <a href="getting-started/overview/">Get started</a>
      <a href="project/upgrade/">What changed in 0.1.3</a>
      <a href="https://github.com/etibiri/PlantVirome">Source code</a>
    </div>
  </div>
  <img src="assets/logo.svg" alt="PlantVirome logo" width="128" height="128">
</div>

## Documentation

[User guide](user-guide/overview.md) · [Command reference](reference/cli.md) · [Provenance](reference/provenance.md) · [Validation evidence](project/evidence.md) · [Cite PlantVirome](project/citation.md) · [FAQ](project/support.md)

## Key features

<div class="pv-grid" markdown="0">
  <article class="pv-card"><div class="pv-label">Reconstruction</div><h3>RCA-aware assembly</h3><p>Detect tandem repeats and reconstruct viral genome consensuses using unit-based or Flye-based assembly.</p></article>
  <article class="pv-card"><div class="pv-label">Discovery</div><h3>Taxonomic characterization</h3><p>Combine protein-based classification with optional nucleotide reference comparisons and satellite screening.</p></article>
  <article class="pv-card"><div class="pv-label">Ecology</div><h3>Virome profiling</h3><p>Assess read support, semi-quantitative abundance and cohort-level viral diversity.</p></article>
  <article class="pv-card"><div class="pv-label">Reproducibility</div><h3>From workstation to HPC</h3><p>Use YAML configurations, resumable steps, container recipes and Slurm execution.</p></article>
</div>

## Workflow overview

<div class="pv-flow" markdown="0"><span>Nanopore reads</span><b>→</b><span>QC &amp; host depletion</span><b>→</b><span>Genome assembly</span><b>→</b><span>Characterization</span><b>→</b><span>Reports &amp; submission files</span></div>

Explore the [pipeline overview](pipeline/overview.md) for the complete workflow.

## Get started

[Explore the user guide](user-guide/overview.md) for project configuration, assembly strategies, batch analysis and HPC execution.

[Read the installation guide](getting-started/installation.md) · [Run your first analysis](getting-started/quickstart.md)

See [installation options](getting-started/installation.md) and [external requirements](getting-started/requirements.md) before selecting an environment.

## Scientific scope

PlantVirome is designed around RCA-enriched long-read datasets. It is not an unbiased census of all plant viruses. Amplification bias, closely related variants and chimeric molecules can affect reconstruction and abundance estimates. Candidate novel genomes and taxonomic assignments require independent validation against appropriate criteria.

## Project information

PlantVirome was developed by Ezechiel Bionimian Tibiri, Merveille Koissi Savi, Christine Tranchant-Dubreuil, and Fidèle Tiendrébéogo. See the [software citation](project/citation.md). Distributed under the MIT License.

When citing PlantVirome, report the software version and, for untagged builds, the full Git commit SHA. The repository includes machine-readable citation metadata in `CITATION.cff` for version 0.1.3.

[GitHub repository](https://github.com/etibiri/PlantVirome) · [PyPI package](https://pypi.org/project/plantvirome/) · [Report an issue](https://github.com/etibiri/PlantVirome/issues)
