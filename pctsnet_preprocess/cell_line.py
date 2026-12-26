"""Cluster cells with the PctsNet cell VGAE and Louvain on all supplied LSI axes."""

import argparse
import csv
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.special import expit
from sklearn.metrics import (
    adjusted_mutual_info_score,
    adjusted_rand_score,
    average_precision_score,
    homogeneity_score,
    normalized_mutual_info_score,
    roc_auc_score,
    silhouette_score,
)

from .cell_model import cluster_cells, train_cells


def _read_cells(path, delimiter):
    """Accept an explicit ID header and legacy R tables with no row-name header."""
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, [])
        rows = list(reader)
    if not header or not rows:
        raise ValueError(f"Empty cell table: {path}")
    if len(rows[0]) == len(header) + 1:
        header.insert(0, "cell_id")
    if len(header) < 2 or any(len(row) != len(header) for row in rows):
        raise ValueError(f"Expected cell identifiers and rectangular data in {path}")
    ids = [row[0] for row in rows]
    if len(set(ids)) != len(ids) or any(not name.strip() or any(c in name for c in "\t\r\n")
                                        for name in ids):
        raise ValueError(f"Invalid, empty or duplicate cell IDs in {path}")
    return ids, header[1:], [row[1:] for row in rows]


def _labels(path, ids):
    names, columns, rows = _read_cells(path, "\t")
    if columns.count("label") == 1:
        column = columns.index("label")
    elif len(columns) == 1:
        column = 0
    else:
        raise ValueError("Multi-column metadata requires one column named 'label'.")
    labels = {name: row[column] for name, row in zip(names, rows)}
    missing = next((name for name in ids if not labels.get(name, "").strip()), None)
    if missing is not None:
        raise ValueError(f"No reference label for LSI cell {missing!r}")
    return [labels[name] for name in ids]


def _device(name):
    if name == "auto":
        name = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(name)
    if device.type == "cuda":
        if not torch.cuda.is_available():
            raise ValueError("CUDA was requested but is unavailable")
        if device.index is not None and device.index >= torch.cuda.device_count():
            raise ValueError(f"CUDA device {device} is unavailable")
    elif device.type != "cpu":
        raise ValueError("Use auto, cpu, cuda, or cuda:N for the device")
    return device


def _write(path, header, rows, delimiter=","):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run_cells(lsi_path, output_dir, *, metadata_path=None, seed=4500, device="auto",
              epochs=None, resolution=None):
    """Fit the cell model without labels and return the path to cell_clusters.tsv."""
    epochs = 5000 if epochs is None else epochs
    if (not 0 <= seed < 2**32 or epochs < 1 or
            (resolution is not None and not 0 < resolution < float("inf"))):
        raise ValueError("Expected a 32-bit unsigned seed, positive epochs and positive resolution.")
    device = _device(device)
    out = Path(output_dir)
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"Choose a new or empty cell output directory: {out}")
    ids, axes, _ = _read_cells(lsi_path, ",")
    # Preserve the original numeric CSV parser and memory layout. Keep the
    # independently validated string IDs, including leading zeros and "NA".
    lsi = pd.read_csv(lsi_path, index_col=0).to_numpy(dtype=np.float64)
    if lsi.shape != (len(ids), len(axes)) or not np.isfinite(lsi).all():
        raise ValueError("LSI must contain only finite numeric values.")
    if resolution is None:
        resolution = 1.2 if lsi.shape[0] < 1000 else 2.0
    reference = None if metadata_path is None else _labels(metadata_path, ids)
    print(f"Clustering {len(ids)} cells from {lsi.shape[1]} LSI axes on {device} "
          f"with seed {seed} and Louvain resolution {resolution}.", flush=True)
    embedding, history, test, false = train_cells(lsi, seed, device, epochs)
    clusters = cluster_cells(embedding, seed, resolution)
    n_clusters = len(np.unique(clusters))
    print(f"Louvain clusters count: {n_clusters}", flush=True)
    # Hash parsed values in cell order, independently of CSV line endings and headers.
    lsi_hash = hashlib.sha256(lsi.astype("<f8", copy=False).tobytes(order="C")).hexdigest()
    metrics = {
        "n_cells": len(ids), "n_clusters": n_clusters, "lsi_dimensions": lsi.shape[1],
        "cluster_sizes": np.bincount(clusters).tolist(),
        "lsi_values_sha256": lsi_hash,
        "cell_ids_sha256": hashlib.sha256("\n".join(ids).encode("utf-8")).hexdigest(),
        "versions": {key: version(key) for key in (
            "numpy", "pandas", "scipy", "torch", "scikit-learn", "networkx", "python-louvain"
        )},
        "torch_threads": torch.get_num_threads(),
        "contrastive_reduction": "ordered",
        "seed": seed, "device": str(device), "resolution": resolution,
        "epochs": len(history), "max_epochs": epochs, "embedding_dim": embedding.shape[1],
        "neighbors": min(10, len(ids) - 1), "held_out_cell_edges": len(test),
        "silhouette": (float(silhouette_score(embedding, clusters))
                       if 1 < n_clusters < len(ids) else None),
    }
    if len(test) == len(false) and len(test):
        pairs = np.vstack((test, false))
        logits = (embedding[pairs[:, 0]] * embedding[pairs[:, 1]]).sum(axis=1)
        scores = expit(logits)
        truth = np.repeat([1, 0], len(test))
        metrics["cell_graph_auc"] = float(roc_auc_score(truth, scores))
        metrics["cell_graph_ap"] = float(average_precision_score(truth, scores))
    if reference is not None:
        metrics.update(
            ARI=float(adjusted_rand_score(reference, clusters)),
            AMI=float(adjusted_mutual_info_score(reference, clusters)),
            NMI=float(normalized_mutual_info_score(reference, clusters)),
            homogeneity=float(homogeneity_score(reference, clusters)),
        )
    out.mkdir(parents=True, exist_ok=True)
    _write(out / "cell_training.csv", ["epoch", "loss", "graph", "feature", "kl", "contrastive"],
           history)
    _write(out / "cell_embeddings.csv",
           ["cell_id"] + [f"z{i + 1}" for i in range(embedding.shape[1])],
           ([name, *vec.tolist()] for name, vec in zip(ids, embedding)))
    with (out / "cell_metrics.json").open("x", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2, allow_nan=False)
        handle.write("\n")
    path = out / "cell_clusters.tsv"
    _write(path, ["cell_id", "cluster"], zip(ids, clusters), "\t")
    print(f"Predicted {n_clusters} clusters. Cell assignments: {path}", flush=True)
    return path


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--data-dir", type=Path,
                        help="Directory containing signac_reductions.csv and signac_metadata.tsv from pctsnet-lsi")
    inputs.add_argument("--lsi", "--signac-reductions", type=Path,
                        help="Explicit LSI CSV with one row per cell and IDs in the first column")
    p.add_argument("--metadata", "--signac-metadata", type=Path,
                   help="Optional reference labels for --lsi, used only for evaluation")
    p.add_argument("--out", "--output-dir", type=Path, required=True, help="New or empty output folder")
    p.add_argument("--seed", type=int, default=4500, help="Cell model and Louvain seed")
    p.add_argument("--device", default="auto", help="auto, cpu, cuda or cuda:N")
    p.add_argument("--epochs", type=int, default=5000, help="Maximum cell VGAE training epochs")
    p.add_argument("--threads", type=int, default=1, help="PyTorch CPU threads")
    p.add_argument("--resolution", type=float,
                   help="Override automatic Louvain resolution (1.2 below 1,000 cells, 2.0 otherwise)")
    args = p.parse_args(argv)
    if args.data_dir is not None:
        if args.metadata is not None:
            p.error("Use --lsi with --metadata for individual paths, or --data-dir alone.")
        args.lsi = args.data_dir / "signac_reductions.csv"
        args.metadata = args.data_dir / "signac_metadata.tsv"
        for path in (args.lsi, args.metadata):
            if not path.is_file():
                p.error(f"Missing Signac output: {path}. For unlabeled data, use --lsi FILE.")
    if args.threads < 1:
        p.error("--threads must be a positive integer.")
    torch.set_num_threads(args.threads)
    try:
        run_cells(args.lsi, args.out, metadata_path=args.metadata, seed=args.seed,
                  device=args.device, epochs=args.epochs, resolution=args.resolution)
    except (OSError, ValueError, RuntimeError, FloatingPointError) as exc:
        p.exit(1, f"Cell clustering failed: {exc}\n")


if __name__ == "__main__":
    main()
