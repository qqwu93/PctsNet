"""Split counts by predicted cluster, aggregate cell vectors and build genomic windows."""
import argparse
import csv
import pickle
import re
import subprocess
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.preprocessing import StandardScaler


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


def layout(peak_ids, window_size=500000, step_size=250000, min_rows=10):
    """Use peak starts, closed windows, and a separate origin per chromosome."""
    if not 0 < step_size <= window_size or min_rows < 2:
        raise ValueError("Require 0 < step <= window size and at least two peaks per window.")
    groups = {}
    for i, peak in enumerate(peak_ids):
        match = re.fullmatch(r"([^:\s]+):(\d+)-(\d+)", peak)
        if not match or int(match[2]) > int(match[3]):
            raise ValueError(f"Invalid peak ID: {peak}. Expected chr:start-end.")
        groups.setdefault(match[1], []).append((int(match[2]), i))
    for chrom in sorted(groups):
        entries = sorted(groups[chrom])
        starts, indices = np.asarray(entries, dtype=np.int64).T
        # Preserve the historical exclusive final start, including a single
        # initial window for a contig on which all peaks share one start.
        stop = max(int(starts[-1]), int(starts[0]) + 1)
        for start in range(int(starts[0]), stop, step_size):
            lo = starts.searchsorted(start)
            hi = starts.searchsorted(start + window_size, side="right")
            if hi - lo >= min_rows:
                yield chrom, start, indices[lo:hi], starts[lo:hi]


def distance_weights(starts):
    # Distinct peaks can share a start. Bound their separation below by 1 bp
    # to avoid infinities and give them the same weight as adjacent starts.
    distance = np.abs(starts[:, None] - starts[None, :])
    return np.power(np.maximum(distance, 1), -0.75)


def build_windows(counts_path, cells_dir, peak_csv, out, *, window_size=500000,
                  step_size=250000, min_peaks=31, cell_types=None, rscript="Rscript"):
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
        raise ValueError("Require 64 cell features and 16 peak features. Retrain archived 128-D vectors.")
    # Keep the source script's 10-peak cutoff for window construction. Training
    # filters to 31 by default, preserving its original window indices and seeds.
    windows = list(layout(peaks, window_size, step_size, min(10, min_peaks)))
    if not any(len(w[2]) >= min_peaks for w in windows):
        raise ValueError(f"No window has at least {min_peaks} peaks. Check the coordinates and input size.")
    out.mkdir(parents=True, exist_ok=True)
    peaks.to_frame(index=False).to_csv(out / "peak_ids.tsv", sep="\t", index=False)
    with (out / "windows.tsv").open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["source_index", "chromosome", "start", "end", "peaks", "eligible"])
        for i, (chrom, start, idx, _) in enumerate(windows):
            writer.writerow([i, chrom, start, start + window_size, len(idx), int(len(idx) >= min_peaks)])

    scaled_peak = StandardScaler().fit_transform(vectors.to_numpy(dtype=float))
    colnames = [f"cell_{i+1}" for i in range(z.shape[1])] + [f"peak_{i+1}" for i in range(vectors.shape[1])]
    # Coordinates and distances are identical across clusters. Compute once.
    weights = [distance_weights(w[3]) for w in windows]
    details = []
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
        frames = [matrix.iloc[w[2]] for w in windows]
        for suffix, values in (("windows", frames), ("distances", weights)):
            with (out / f"{cid}_{suffix}.pkl").open("xb") as f:
                pickle.dump(values, f, protocol=pickle.HIGHEST_PROTOCOL)
        details.append((cid, sub.shape[1], sub.shape[0], matrix.shape[1], len(frames),
                        sum(len(frame) >= min_peaks for frame in frames)))
        print(f"Cluster {cid}: {sub.shape[1]} cells, {len(peaks)} peaks, "
              f"{matrix.shape[1]} features, {details[-1][-1]} training windows", flush=True)
        del sub, means, matrix, frames, scaled_cell
    pd.DataFrame(details, columns=["cluster", "cells", "peaks", "features", "windows", "eligible_windows"]
                 ).to_csv(out / "cluster_summary.tsv", sep="\t", index=False)
    return types


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, required=True, help="Filtered peak-by-cell counts (RDS or CSV)")
    p.add_argument("--rscript", default="Rscript", help="Rscript executable for reading RDS counts")
    p.add_argument("--cells-dir", type=Path, required=True)
    p.add_argument("--peak-embedding", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cell-types", nargs="+", type=int)
    p.add_argument("--window-size", type=int, default=500000)
    p.add_argument("--step-size", type=int, default=250000)
    p.add_argument("--min-peaks", type=int, default=31)
    args = p.parse_args()
    build_windows(args.counts, args.cells_dir, args.peak_embedding, args.out,
                  window_size=args.window_size, step_size=args.step_size,
                  min_peaks=args.min_peaks, cell_types=args.cell_types, rscript=args.rscript)


if __name__ == "__main__":
    main()
