#!/usr/bin/env bash
# Optional HTSlib interoperability step; never replace an existing output directory.
set -euo pipefail
[[ $# == 2 ]] || { echo 'Usage: compress_index.sh INPUT.vcf NEW_OUTPUT_DIR' >&2; exit 2; }
[[ -f "$1" && ! -e "$2" && ! -L "$2" ]] || { echo 'Invalid input or output already exists' >&2; exit 2; }
command -v bcftools >/dev/null || { echo 'bcftools required' >&2; exit 2; }
mkdir -- "$2"
if ! (bcftools view -Oz -o "$2/filtered.vcf.gz" "$1" && bcftools index -c "$2/filtered.vcf.gz" && bcftools stats "$2/filtered.vcf.gz" > "$2/bcftools_stats.txt" && bcftools --version > "$2/bcftools_version.txt" && cd "$2" && sha256sum filtered.vcf.gz filtered.vcf.gz.csi bcftools_stats.txt bcftools_version.txt > outputs.sha256); then
  echo 'Compression/index failed; inspect the incomplete directory, do not use its outputs.' >&2; exit 2
fi
