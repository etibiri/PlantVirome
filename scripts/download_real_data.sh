#!/usr/bin/env bash
# Télécharge les 8 runs RCA-Nanopore réels dans data/real/<SRR>/<SRR>.fastq.gz
# Usage: bash scripts/download_real_data.sh [dossier_sortie] [threads]
# Les runs étant sous embargo, lancer ce script depuis une machine/compte autorisé
# (sinon: "object has not been published"). Reprend là où il s'est arrêté.
set -euo pipefail
OUT="${1:-data/real}"; T="${2:-8}"
RUNS="SRR37431444 SRR37431427 SRR37431436 SRR37721842 SRR37721847 SRR37721835 SRR37721834 SRR37431438"
mkdir -p "$OUT"
for r in $RUNS; do
  [ -s "$OUT/$r/$r.fastq.gz" ] && { echo "[skip] $r"; continue; }
  echo "[get] $r"
  prefetch "$r" -O "$OUT/.sra" --max-size 100G
  mkdir -p "$OUT/$r"
  fasterq-dump "$OUT/.sra/$r" -O "$OUT/$r" -e "$T" --skip-technical -t "$OUT/.tmp"
  # Nanopore = lectures simples ; fasterq-dump peut produire <SRR>.fastq ou _1/_2
  cat "$OUT/$r"/"$r"*.fastq | gzip -c > "$OUT/$r/$r.fastq.gz"
  rm -f "$OUT/$r"/"$r"*.fastq; rm -rf "$OUT/.sra/$r"
done
rm -rf "$OUT/.sra" "$OUT/.tmp"
echo "Fait. Résumé :"; seqkit stats "$OUT"/*/*.fastq.gz
