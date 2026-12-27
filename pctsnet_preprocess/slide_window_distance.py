"""Create overlapping genomic windows and distance weights for each cell cluster."""
import argparse
import csv
from pathlib import Path
import pickle
import re
import sys

import numpy as np
import pandas as pd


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


def _window_plan(peaks, out, window_size, step_size, min_peaks):
    # Keep the source script's 10-peak cutoff for window construction. Training
    # filters to 31 by default, preserving its original window indices and seeds.
    windows = list(layout(peaks, window_size, step_size, min(10, min_peaks)))
    if not any(len(w[2]) >= min_peaks for w in windows):
        raise ValueError(f"No window has at least {min_peaks} peaks. Check the coordinates and input size.")
    out.mkdir(parents=True, exist_ok=True)
    with (out / "windows.tsv").open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["source_index", "chromosome", "start", "end", "peaks", "eligible"])
        for i, (chrom, start, idx, _) in enumerate(windows):
            writer.writerow([i, chrom, start, start + window_size, len(idx), int(len(idx) >= min_peaks)])

    return windows, [distance_weights(w[3]) for w in windows]


def save_windows(matrices, out, *, window_size=500000, step_size=250000, min_peaks=31):
    """Use the same peak order, genomic windows and distance matrices for every cluster."""
    out = Path(out)
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"Choose a new or empty output directory: {out}")
    if not 0 < step_size <= window_size or min_peaks < 2:
        raise ValueError("Require 0 < step <= window size and at least two peaks per window.")
    details = []
    for cid, n_cells, matrix in matrices:
        if not details:
            peaks, columns = matrix.index, matrix.columns
            windows, weights = _window_plan(peaks, out, window_size, step_size, min_peaks)
            eligible = sum(len(w[2]) >= min_peaks for w in windows)
        elif not matrix.index.equals(peaks) or not matrix.columns.equals(columns):
            raise ValueError(f"Cluster {cid}: inconsistent peak IDs or feature columns.")
        frames = [matrix.iloc[w[2]] for w in windows]
        for suffix, values in (("windows", frames), ("distances", weights)):
            with (out / f"{cid}_{suffix}.pkl").open("xb") as f:
                pickle.dump(values, f, protocol=pickle.HIGHEST_PROTOCOL)
        details.append((cid, n_cells, *matrix.shape, len(windows), eligible))
        print(f"Cluster {cid}: {n_cells} cells, {len(peaks)} peaks, "
              f"{matrix.shape[1]} features, {eligible} training windows", flush=True)
        del frames, matrix
    if not details:
        raise ValueError("No cluster matrices found.")
    pd.DataFrame(details, columns=["cluster", "cells", "peaks", "features", "windows", "eligible_windows"]
                 ).to_csv(out / "cluster_summary.tsv", sep="\t", index=False)
    return [row[0] for row in details]


def _saved_matrices(root):
    # Consume only completed pctsnet-contact runs. Pickles must come from a trusted run.
    summary = pd.read_csv(root / "cluster_summary.tsv", sep="\t")
    if list(summary.columns) != ["cluster", "cells", "peaks", "features"] or summary.empty:
        raise ValueError("Expected cluster_summary.tsv from pctsnet-contact.")
    if (not pd.api.types.is_integer_dtype(summary.cluster) or summary.cluster.duplicated().any()
            or (summary.cluster < 0).any()):
        raise ValueError("Cluster IDs must be distinct nonnegative integers.")
    for cid, n_cells, n_peaks, n_features in summary.itertuples(index=False, name=None):
        matrix = pd.read_pickle(root / f"combined_{cid}.pkl")
        if (not isinstance(matrix, pd.DataFrame) or matrix.shape != (n_peaks, n_features)
                or not matrix.index.is_unique or not matrix.columns.is_unique
                or not np.isfinite(matrix.to_numpy(dtype=float)).all()):
            raise ValueError(f"Invalid combined matrix for cluster {cid}.")
        yield cid, n_cells, matrix
        del matrix


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if any(arg == "--counts" or arg.startswith("--counts=") for arg in argv):
        if __package__:
            from .contact import main as combined_main
        else:
            from contact import main as combined_main
        return combined_main(argv)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--combined-dir", type=Path, required=True,
                        help="Trusted output directory from pctsnet-contact")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--window-size", type=int, default=500000)
    parser.add_argument("--step-size", type=int, default=250000)
    parser.add_argument("--min-peaks", type=int, default=31)
    args = parser.parse_args(argv)
    try:
        save_windows(_saved_matrices(args.combined_dir), args.out, window_size=args.window_size,
                     step_size=args.step_size, min_peaks=args.min_peaks)
    except (OSError, ValueError, pickle.UnpicklingError, EOFError) as exc:
        parser.exit(1, f"Window construction failed: {exc}\n")


if __name__ == "__main__":
    main()
