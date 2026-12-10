# Databases and reference genomes

PlantVirome uses two complementary reference strategies: translated protein searches for broad classification and optional nucleotide comparisons for species assignment. The protein database is required by the classification step; nucleotide references are not required to run a discovery-oriented analysis.

## 1. Build the viral protein database

From your analysis directory, with DIAMOND available and network access to NCBI:

```bash
plantvirome download-db --outdir db/refseq_viral --threads 8
```

The command downloads RefSeq viral proteins and NCBI taxonomy, builds a DIAMOND database with taxonomic mappings, and writes:

```text
db/refseq_viral/
├── viral_protein.dmnd
├── taxdump/
└── download.json
```

This is a selected output tree, not an exhaustive listing. Use `--keep-raw` to retain the raw downloads. Database size and download duration vary with the current NCBI release.

Add the paths printed by the command to your YAML (prefer absolute paths for portable execution across working directories):

```yaml
databases:
  viral_protein: db/refseq_viral/viral_protein.dmnd
  taxdump: db/refseq_viral/taxdump
```

A custom DIAMOND database must be constructed with appropriate taxonomic mappings. Preserve `download.json` and checksums of reference files to document the database snapshot used in your analysis.

## 2. Optional: download nucleotide references

For begomovirus-focused work:

```bash
plantvirome download-refs --taxon Begomovirus --outdir db/begomovirus
```

This retrieves RefSeq reference genomes and generates `refs.fasta`, `refs.tsv`, `refs.faa` and `download.json`. Non-RefSeq accessions can be added with repeatable `--extra ACC` or `--extra ACC=TAXID` arguments. Verify accession and taxon mappings before use.

```yaml
species:
  reference: db/begomovirus/refs.fasta
  taxon: Begomovirus
  species_threshold: 0.91
  strain_threshold: 0.94
```

These thresholds illustrate the bundled begomovirus preset for DNA-A / monopartite genome comparison. Verify current ICTV criteria and the relevant genome component for any formal taxonomic claim. A partial or borderline match requires review. A DNA-B assignment alone is not a formal species demarcation.

!!! warning "Protein classification is not species demarcation"
    Shared viral proteins can lead LCA classification to stop at genus level. Nucleotide assignment is a separate optional step. Reference coverage, alignment identity, recombination and reference quality affect interpretation. A candidate below a threshold is not automatically a newly established species.

## 3. Optional: reference proteins and satellites

Reference CDS proteins support gene naming and missing/truncated gene checks. If needed, regenerate the protein file:

```bash
plantvirome download-proteins db/begomovirus/refs.tsv
```

Configure `genbank.protein_refs: db/begomovirus/refs.faa` or use the separate `annotate` command (see `plantvirome annotate --help`). For satellite analysis, provide appropriate reference FASTA files in `satellite.groups` and choose group-specific length windows and identity thresholds. Protein-based searches alone can miss noncoding satellites.

## 4. Optional: host references

The `host.references` list can contain nuclear, organellar or other host FASTA sequences. With no references, all QC reads pass through as non-host. A partial panel leaves residual host sequences; endogenous viral elements may be classified as host. Host-labelled reads are retained separately rather than destroyed.

Next: [Quick start](quickstart.md).
