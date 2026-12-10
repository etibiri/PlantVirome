# Assembly strategies

PlantVirome implements a repeat-consensus approach (`units`) and a Flye-based approach (`flye`). Neither is universally superior. Choose based on molecule structure, read length, viral diversity and independent support.

| Strategy | Assembly input | Strength | Principal limitation |
|---|---|---|---|
| Units | Clean RCA unit consensuses | Repeat-based error correction | Poor recovery without long tandem reads; close variants may merge |
| Flye raw | Unfiltered, untrimmed reads | Retains all raw molecules | Adapters, low quality and host complexity |
| Flye qc | All QC reads | Quality filtering without host exclusion | Residual host complexity |
| Flye nonhost | Host-depleted QC reads | Reduced complexity | Host-like viruses may be lost |
| Flye viral | QC reads with DIAMOND viral protein hits | Enrichment before assembly, including host-labelled hits | Reference bias; noncoding satellites and divergent viruses may be missed |

## Units

```yaml
rca:
  min_copies: 2
  min_period: 300
  max_period: 20000
  min_read_cover: 0.8
assemble:
  method: units
  min_identity: 0.85
  min_cover: 0.9
  min_cluster_units: 3
  min_units: 20
  circ_min_support: 3
```

TideHunter detects tandem repeat regions and derives unit consensuses. Reads with multiple or partial repeat regions are flagged, rather than included in the clean unit assembly. Near-identical recombinant or chimeric templates can still escape detection. Units are clustered relative to a seed, allowing rotation; consensus may collapse strain diversity. An empty assembly can be a legitimate result when clean units are insufficient.

## Flye

```yaml
assemble:
  method: flye
  flye_mode: nano-hq
  flye_reads: viral
  flye_viral_evalue: 1e-5
  flye_max_bases: 20000000
  flye_seed: 1
  flye_collapse_multimers: true
  flye_min_coverage: 15.0
  polish_rounds: 2
  polish_max_bases: 50000000
  polish_medaka_model: null
```

Flye runs in metagenome mode. Choose the read mode appropriate to the sequencing error profile. `viral` requires `databases.viral_protein`. For `raw`, configure the mode before QC so `qc/raw.fastq.gz` is retained. Flye can reconstruct tandem multimers rather than single genome copies; the optional collapse step attempts to recover the unit. Its coverage threshold is based on Flye-reported depth, not full-library read support. The random base budget limits computation but may lose rare templates; `null` removes the cap and can be expensive. Record the seed, input size and retained bases.

## Polishing and independent support

Racon uses non-host reads (default two rounds); `polish_rounds: 0` disables Racon. Optional Medaka requires external installation and a matching basecaller model. Circular junction handling reduces edge artifacts but does not prove correctness. Polishing can introduce substitutions; compare pre-polish and final sequences and inspect read-level support. For high-accuracy reads, assess whether polishing actually improves results against a truth set.

## Compare strategies

Create two complete configuration files differing only in the assembly settings, then run into separate output roots:

```bash
plantvirome run --config units.yaml --outdir results-units --sample S01 --reads reads/S01/
plantvirome run --config flye.yaml --outdir results-flye --sample S01 --reads reads/S01/
```

Compare genome lengths, circularity evidence, aligned breadth, read depth, reference identity, gene completeness and possible chimeras. Account for rotation and reverse complement when comparing sequences. Do not select a method merely because it produces more contigs. A genuine rare virus may have shallow coverage, while a high-depth artifact may pass filters. Validate candidate genomes using independent read evidence and, where feasible, laboratory confirmation.
