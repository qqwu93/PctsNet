#!/usr/bin/env bash
# A small interface test using synthetic counts and precomputed mock hits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="${1:-$(mktemp -d)}"
mkdir -p "$work"
src="$work/inputs"
Rscript --vanilla "$here/make_pipeline_example.R" "$src"
pctsnet-preprocess --mode jaspar --counts "$src/count_matrix.RDS" \
  --metadata "$src/metadata.tsv" --motif-tf "$src/motif_TF.txt" \
  --fimo-tsv "$src/fimo.tsv" --ppi "$src/protein_protein.txt" \
  --out "$work/preprocessed" --seed 4500 --workers 1
pctsnet-run --data-dir "$work/preprocessed" --output-dir "$work/run" \
  --device cpu --threads 1 --lsi-dims 10 --cell-epochs 160 --peak-epochs 3
python "$here/check_pipeline.py" "$work/run"
echo "Output: $work/run"
