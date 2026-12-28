#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
OUT=${1:?Usage: run_demo.sh NEW_OUTPUT_DIRECTORY}
"$ROOT/scripts/vcf-toolkit" --input "$ROOT/examples/demo/input.vcf" --samples "$ROOT/examples/demo/samples.tsv" --out "$OUT" --min-call-rate 0.75 --min-group-call-rate 0.5
python3 "$ROOT/scripts/verify_demo.py" "$OUT"
