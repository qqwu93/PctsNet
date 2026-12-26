"""Train 16-dimensional PPI vectors using the PctsNet preprocessing trainer."""

import argparse
from pathlib import Path
import subprocess

from preprocessing.pctsnet_preprocess.cli import train_node2vec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ppi", type=Path, default=Path("protein_protein_zuizhong.txt"))
    parser.add_argument("--out", type=Path, default=Path("node2vec_embeddings.txt"))
    parser.add_argument("--seed", type=int, default=4500)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"Output already exists. Choose a new --out path: {args.out}")
    try:
        train_node2vec(args.ppi, args.out, args.seed, args.workers)
    except (OSError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Node2Vec training failed: {exc}\n")


if __name__ == "__main__":
    main()
