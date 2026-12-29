# Genome annotation and coding completeness

## Algorithm
Default GenBank ORF prediction uses Pyrodigal-GV. With reference proteins, a separate homology module enumerates ATG-to-stop ORFs on six frames, including overlapping frames, and searches them using DIAMOND BLASTp. Minimum ORF length defaults to 60 aa. Naming requires at least 35% protein identity and 50% subject coverage; subject coverage is alignment length divided by reference protein length. A reference protein is found at coverage at least 0.8 and identity at least 35%, truncated below the coverage threshold if identity passes, missing otherwise.

References are ranked by found count, truncated count and summed best bitscores. Up to ten closest scored references define core normalized product names present in at least half of them; only proteins at least `expect_min_aa` (100) are expected. Unnamed gene-finder ORFs not overlapping named ORFs are merged. These are heuristic expected genes, not a universal completeness estimate.

## Inputs and outputs
```bash
plantvirome annotate genomes.fasta --proteins db/begomovirus/refs.faa --outdir annotation --threads 4
```
Standalone outputs `annotation.tsv`, `genome_qc.tsv`, `features.tbl`. Integrated GenBank uses `genbank.protein_refs`, `min_orf_aa`, `expect_min_aa` and can flag missing/truncated genes for review.

## Limitations
ORFs spanning the linearization origin can be missed; non-ATG starts, splicing, frameshifts and divergent genes are problematic. Homology does not demonstrate function. Review gene boundaries, motifs, overlaps and stop codons against curated references; a missing gene can reflect true biology or an assembly error.

## Implementation reference

[Source code at e3ad327](https://github.com/etibiri/PlantVirome/blob/e3ad327/src/plantvirome/steps/annotate.py).

This page was originally written for snapshot `e3ad327`. Check the installed version for differences. Software defaults require independent scientific validation.

## Further reading

[Pyrodigal-GV](https://github.com/althonos/pyrodigal-gv) · [DIAMOND](https://github.com/bbuchfink/diamond).
