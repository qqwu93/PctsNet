"""Combine accessible-cell and peak embeddings for each predicted cluster."""
import argparse
import csv
import subprocess
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.preprocessing import StandardScaler

# Keep these helpers importable from contact for existing Python callers.
if __package__:
    from .slide_window_distance import distance_weights, layout, save_windows
else:
    from slide_window_distance import distance_weights, layout, save_windows


def read_table(path, sep=","):
    # Reading the ID as an ordinary string column keeps e.g. 001 distinct from 1.
    frame = pd.read_csv(path, sep=sep, dtype={0: str}, keep_default_na=False)
    if frame.shape[1] < 2 or frame.empty:
        raise ValueError(f"Missing data or columns: {path}")
    frame = frame.set_index(frame.columns[0], verify_integrity=True)
    if (frame.index == "").any():
        raise ValueError(f"Missing row IDs: {path}")
    return frame


def align(frame, ids, kind):
    if not ids.is_unique or not frame.index.is_unique:
        raise ValueError(f"Duplicate {kind} IDs")
    if len(frame) != len(ids) or not ids.isin(frame.index).all():
        raise ValueError(f"{kind} IDs disagree with count matrix. Check inputs and filtering.")
    return frame.loc[ids]


def read_counts(path, *, rscript="Rscript"):
    if Path(path).suffix.lower() == ".rds":
        # Matrix Market carries the sparse values. Keep cell and peak IDs as
        # strings in separate streams so leading zeroes and literal NA survive.
        helper = Path(__file__).with_name("read_window_counts.R")
        with TemporaryDirectory(prefix="pctsnet-counts-") as tmp:
            subprocess.run([str(rscript), "--vanilla", str(helper), str(path), tmp], check=True)
            work = Path(tmp)
            peaks = pd.Index((work / "peaks.txt").read_text(encoding="utf-8").splitlines(),
                             name="peak")
            cells = pd.Index((work / "cells.txt").read_text(encoding="utf-8").splitlines(),
                             name="cell_id")
            counts = sparse.csr_matrix(mmread(work / "counts.mtx"), dtype=np.float64)
        if counts.shape != (len(peaks), len(cells)):
            raise ValueError("RDS count dimensions disagree with peak and cell IDs.")
        return counts, peaks, cells

    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream))
    cells = pd.Index(header[1:], name="cell_id")
    if not cells.is_unique or "" in cells or not len(cells):
        raise ValueError("Count matrix requires unique, nonempty cell IDs.")
    blocks, peaks = [], []
    for df in pd.read_csv(path, dtype={0: str}, keep_default_na=False, chunksize=4096):
        peaks.extend(df.iloc[:, 0])
        block = df.iloc[:, 1:].to_numpy(dtype=np.float64)
        if block.shape[1] != len(cells) or not np.isfinite(block).all() or np.any(block < 0):
            raise ValueError("Counts must be finite and nonnegative, with one column per cell.")
        blocks.append(sparse.csr_matrix(block))
    ids = pd.Index(peaks, name="peak")
    if not len(ids) or not ids.is_unique or "" in ids:
        raise ValueError("Count matrix requires unique, nonempty peak IDs.")
    return sparse.vstack(blocks, format="csr"), ids, cells


def mean_accessible(counts, embedding):
    """Each accessible cell contributes once, irrespective of read count."""
    present = counts.astype(bool).astype(np.float32)
    totals = np.asarray(present.sum(axis=1))
    sums = present @ np.asarray(embedding, dtype=np.float32)
    return np.divide(sums, totals, out=np.zeros_like(sums), where=totals > 0)


def _combined_matrices(counts_path, cells_dir, peak_csv, out, *, cell_types=None,
                       rscript="Rscript"):
    """Write per-cluster inputs and yield one matrix at a time to the next stage."""
    cells_dir, out = Path(cells_dir), Path(out)
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"Choose a new or empty output directory: {out}")
    counts, peaks, cells = read_counts(counts_path, rscript=rscript)
    labels = align(read_table(cells_dir / "cell_clusters.tsv", "\t"), cells, "Cluster cell")
    z = align(read_table(cells_dir / "cell_embeddings.csv"), cells, "Embedding cell")
    vectors = align(read_table(peak_csv), peaks, "Peak")
    if list(labels.columns) != ["cluster"] or not labels.cluster.astype(str).str.fullmatch(r"\d+").all():
        raise ValueError("Expected cell_id and nonnegative integer cluster columns")
    labels = labels.cluster.to_numpy(dtype=np.int64)
    types = sorted(set(labels.tolist()))
    if cell_types is not None:
        if not cell_types or len(set(cell_types)) != len(cell_types) or set(cell_types) - set(types):
            raise ValueError(f"Choose unique cluster IDs from {types}")
        types = sorted(cell_types)
    if not np.isfinite(z.to_numpy(dtype=float)).all() or not np.isfinite(vectors.to_numpy(dtype=float)).all():
        raise ValueError("Cell and peak vectors must be finite.")
    if z.shape[1] != 64 or vectors.shape[1] != 16:
        raise ValueError("Expected 64 cell embedding columns and 16 peak embedding columns.")
    out.mkdir(parents=True, exist_ok=True)
    peaks.to_frame(index=False).to_csv(out / "peak_ids.tsv", sep="\t", index=False)
    scaled_peak = StandardScaler().fit_transform(vectors.to_numpy(dtype=float))
    colnames = [f"cell_{i+1}" for i in range(z.shape[1])] + [f"peak_{i+1}" for i in range(vectors.shape[1])]
    for cid in types:
        mask = labels == cid
        sub = counts[:, mask]
        if sub.shape[1] == 1:
            warnings.warn(f"Cluster {cid} has only one cell. Interpret its network with caution.")
        sparse.save_npz(out / f"counts_{cid}.npz", sub)
        cells[mask].to_frame(index=False).to_csv(out / f"cells_{cid}.tsv", sep="\t", index=False)
        means = mean_accessible(sub, z.to_numpy()[mask])
        scaled_cell = StandardScaler().fit_transform(means.astype(np.float64))
        matrix = pd.DataFrame(np.column_stack((scaled_cell, scaled_peak)), index=peaks, columns=colnames)
        matrix.to_pickle(out / f"combined_{cid}.pkl")
        yield cid, sub.shape[1], matrix
        del sub, means, matrix, scaled_cell


def build_combined(counts_path, cells_dir, peak_csv, out, *, cell_types=None, rscript="Rscript"):
    """Save a manifest after all cluster matrices have been written."""
    matrices = _combined_matrices(counts_path, cells_dir, peak_csv, out,
                                  cell_types=cell_types, rscript=rscript)
    rows = []
    for cid, n_cells, matrix in matrices:
        rows.append((cid, n_cells, *matrix.shape))
        print(f"Cluster {cid}: {n_cells} cells, {len(matrix)} peaks, {matrix.shape[1]} features",
              flush=True)
        del matrix
    pd.DataFrame(rows, columns=["cluster", "cells", "peaks", "features"]).to_csv(
        Path(out) / "cluster_summary.tsv", sep="\t", index=False)
    return [row[0] for row in rows]


def build_windows(counts_path, cells_dir, peak_csv, out, *, window_size=500000,
                  step_size=250000, min_peaks=31, cell_types=None, rscript="Rscript"):
    """Stream matrices to window construction in the original one-command workflow."""
    matrices = _combined_matrices(counts_path, cells_dir, peak_csv, out,
                                  cell_types=cell_types, rscript=rscript)
    return save_windows(matrices, out, window_size=window_size, step_size=step_size,
                        min_peaks=min_peaks)


def _inputs(parser):
    parser.add_argument("--counts", type=Path, required=True, help="Filtered peak-by-cell counts (RDS or CSV)")
    parser.add_argument("--cells-dir", type=Path, required=True,
                        help="Directory with cell_clusters.tsv and cell_embeddings.csv")
    parser.add_argument("--peak-embedding", type=Path, required=True, help="16-dimensional peak_embedding.csv")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cell-types", nargs="+", type=int)


def contact_main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    _inputs(parser)
    args = parser.parse_args(argv)
    try:
        build_combined(args.counts, args.cells_dir, args.peak_embedding, args.out,
                       cell_types=args.cell_types, rscript=args.rscript)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Feature concatenation failed: {exc}\n")


def main(argv=None):
    """Legacy pctsnet-windows invocation with direct counts and embedding inputs."""
    parser = argparse.ArgumentParser(description="Combine features and construct genomic windows.")
    _inputs(parser)
    parser.add_argument("--window-size", type=int, default=500000)
    parser.add_argument("--step-size", type=int, default=250000)
    parser.add_argument("--min-peaks", type=int, default=31)
    args = parser.parse_args(argv)
    build_windows(args.counts, args.cells_dir, args.peak_embedding, args.out,
                  window_size=args.window_size, step_size=args.step_size,
                  min_peaks=args.min_peaks, cell_types=args.cell_types, rscript=args.rscript)


if __name__ == "__main__":
    contact_main()
