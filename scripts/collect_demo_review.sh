#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 ]] || { echo 'Usage: collect_demo_review.sh DEMO_DIR NEW_ARCHIVE.tar.gz' >&2; exit 2; }
DIR=$(realpath -- "$1"); OUT=$(realpath -m -- "$2")
[[ -d "$DIR" && ! -e "$OUT" && ! -L "$OUT" && ! -e "$OUT.sha256" && ! -L "$OUT.sha256" ]] || { echo 'Invalid directory or output exists' >&2; exit 2; }
[[ "$OUT" != "$DIR/"* ]] || { echo 'Archive must be outside demo directory' >&2; exit 2; }
(cd "$DIR" && sha256sum -c outputs.sha256)
tar -C "$DIR" -czf "$OUT" -- filtered.vcf site_audit.tsv sample_qc.tsv group_qc.tsv summary.json report.html outputs.sha256
(cd "$(dirname "$OUT")" && sha256sum "$(basename "$OUT")" > "$(basename "$OUT").sha256")
