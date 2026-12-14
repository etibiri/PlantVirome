#!/usr/bin/env bash
# Download the 66 published sweetpotato MinION runs of BioProject PRJNA1460897 from ENA
# into <out>/<SRR>_1.fastq.gz and check their md5. Resumes where it stopped.
# Usage: bash scripts/download_real_data.sh [output_dir]
set -euo pipefail
OUT="${1:-data/real/PRJNA1460897}"
mkdir -p "$OUT"
curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1460897&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv" \
  -o "$OUT/filereport.tsv"
tail -n +2 "$OUT/filereport.tsv" | while IFS=$'\t' read -r run ftp md5; do
  f="$OUT/$(basename "$ftp")"
  if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$md5" ]; then echo "[skip] $run"; continue; fi
  echo "[get] $run"
  curl -fSL -C - "https://$ftp" -o "$f"
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$md5" ] || { echo "md5 mismatch: $run" >&2; exit 1; }
done
echo "Done: $(ls "$OUT"/*.fastq.gz | wc -l) files"
