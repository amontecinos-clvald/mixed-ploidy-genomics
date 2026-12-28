#!/usr/bin/env bash
set -euo pipefail
D=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
OUT=${1:?Usage: run_demo.sh NEW_OUTPUT_DIRECTORY}
bash "$D/scripts/mixed-ploidy-genomics" --input "$D/examples/demo/input.vcf" --samples "$D/examples/demo/samples.tsv" --out "$OUT" --min-dp 8 --min-gq 20 --min-call-rate 0.75
python3 "$D/scripts/verify_demo.py" "$OUT"
(cd "$OUT" && sha256sum -c outputs.sha256)
