#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
mode="${1:-fixed}"
work="${2:-$(mktemp -d)}"
mkdir -p "$work"
src="$work/input"
dst="$work/output"
Rscript --vanilla "$here/make_example.R" "$src"
args=(--mode jaspar --counts "$src/count_matrix.RDS" --metadata "$src/metadata.tsv"
      --motif-tf "$src/motif_TF.txt" --motifs "$src/motifs.meme"
      --ppi "$src/protein_protein_zuizhong.txt" --out "$dst" --seed 4500 --workers 1)
check=()
case "$mode" in
  fixed) args+=(--fimo-tsv "$src/fimo.tsv" --tf-vectors "$src/vectors.txt") ;;
  trained) args+=(--fimo-tsv "$src/fimo.tsv"); check+=(--trained) ;;
  fresh) args+=(--peak-fasta "$src/peak_seq.txt"); check+=(--trained) ;;
  *) echo 'Usage: bash example/run_demo.sh [fixed|trained|fresh] [new-work-dir]' >&2; exit 2 ;;
esac
pctsnet-preprocess "${args[@]}"
Rscript --vanilla "$here/check_example.R" "$dst" "${check[@]}"
echo "Output: $dst"
