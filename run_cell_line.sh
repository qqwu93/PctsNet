#!/usr/bin/env bash
# Supply an input folder with the cell_line counts and the selected mode's motif and PPI files.
set -euo pipefail
if [[ $# -lt 2 ]]; then
  echo 'Usage: bash run_cell_line.sh INPUT_DIR NEW_OUTPUT_DIR [jaspar|homer|train|replay] [extra CLI options]' >&2
  exit 2
fi
d="$1"
out="$2"
mode="${3:-jaspar}"
shift 2
if [[ $# -gt 0 ]]; then shift; fi
args=(--counts "$d/count_matrix.RDS" --motif-tf "$d/motif_TF.txt"
      --ppi "$d/protein_protein.txt" --out "$out" --seed 4500 --workers 1)
if [[ -f "$d/metadata.tsv" ]]; then args+=(--metadata "$d/metadata.tsv"); fi
case "$mode" in
  jaspar)
    args+=(--mode jaspar --motifs "$d/JASPAR2022_CORE_vertebrates_non-redundant_v2.meme"
           --peak-fasta "$d/peak_seq.txt")
    ;;
  homer|train|replay)
    args+=(--mode homer --motifs "$d/homer_results/homerMotifs_biduishang.all_change.all_change"
           --tomtom "$d/tomtom_cell_line/tomtom.tsv")
    if [[ "$mode" == homer ]]; then
      args+=(--peak-fasta "$d/peak_seq.txt")
    else
      args+=(--fimo-tsv "$d/fimo_scan/fimo.tsv")
    fi
    if [[ "$mode" == replay ]]; then args+=(--tf-vectors "$d/node2vec_embeddings.txt"); fi
    ;;
  *) echo "Unknown mode: $mode" >&2; exit 2 ;;
esac
pctsnet-preprocess "${args[@]}" "$@"
