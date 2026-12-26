"""From a filtered peak matrix to one Pearson interaction network per predicted cluster."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

from . import __version__


def lsi(counts, output, metadata=None, *, dims=50, seed=1234, rscript="Rscript"):
    script = Path(__file__).with_name("signac_to_python.R")
    cmd = [str(rscript), "--vanilla", str(script), "--counts", str(counts),
           "--out", str(output), "--dims", str(dims), "--seed", str(seed)]
    if metadata is not None:
        cmd += ["--metadata", str(metadata)]
    subprocess.run(cmd, check=True)


def lsi_main(argv=None):
    p = argparse.ArgumentParser(description="Apply Signac TF-IDF, q10 feature selection and LSI.")
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--data-dir", type=Path,
                        help="Directory with count_matrix_filter2.RDS and metadata_filter.tsv from pctsnet-embed")
    source.add_argument("--counts", type=Path, help="Explicit path to a peak-by-cell RDS matrix")
    p.add_argument("--metadata", type=Path, help="Cell labels for use with --counts")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--dims", type=int, default=50)
    p.add_argument("--seed", type=int, default=1234)
    p.add_argument("--rscript", default="Rscript")
    a = p.parse_args(argv)
    if a.data_dir is not None:
        if a.metadata is not None:
            p.error("Use --counts with --metadata for individual paths, or --data-dir alone.")
        a.counts = a.data_dir / "count_matrix_filter2.RDS"
        a.metadata = a.data_dir / "metadata_filter.tsv"
    try:
        lsi(a.counts, a.out, a.metadata, dims=a.dims, seed=a.seed, rscript=a.rscript)
    except (OSError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"LSI failed: {exc}\n")


def arguments(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--data-dir", type=Path, required=True, help="Output of pctsnet-embed or pctsnet-preprocess")
    p.add_argument("--output-dir", "--out", type=Path, required=True, help="New or empty result directory")
    p.add_argument("--no-metadata", action="store_true", help="Ignore optional reference labels")
    p.add_argument("--rscript", default="Rscript", help="Rscript executable")
    p.add_argument("--lsi-dims", type=int, default=50)
    p.add_argument("--lsi-seed", type=int, default=1234)
    p.add_argument("--seed", type=int, default=4500, help="Cell and peak VGAEs and Louvain")
    p.add_argument("--device", default="auto", help="auto, cpu, cuda or cuda:N")
    p.add_argument("--threads", type=int, default=1, help="PyTorch CPU threads")
    p.add_argument("--cell-epochs", type=int, default=5000, help="Maximum cell training epochs")
    p.add_argument("--resolution", type=float,
                   help="Override automatic Louvain resolution (1.2 below 1,000 cells, 2.0 otherwise)")
    p.add_argument("--cell-types", nargs="+", default=["all"], help="all or one or more predicted cluster IDs")
    p.add_argument("--window-size", type=int, default=500000, help="Window size in bp")
    p.add_argument("--step-size", type=int, default=250000, help="Window step in bp")
    p.add_argument("--min-peaks", type=int, default=31, help="Minimum peaks per training window")
    p.add_argument("--k", type=int, default=10, help="Peak KNN neighbours")
    p.add_argument("--peak-epochs", type=int, default=5000, help="Maximum epochs per cluster")
    p.add_argument("--patience", type=int, default=50, help="Peak early stopping patience, 0 disables")
    p.add_argument("--batch-size", type=int, default=32, help="Maximum windows per peak batch")
    p.add_argument("--pairs-only", action="store_true", help="Skip the large per-window results pickle")
    a = p.parse_args(argv)
    if (min(a.threads, a.cell_epochs, a.peak_epochs, a.lsi_dims, a.batch_size, a.k) < 1
            or not 0 <= a.lsi_seed < 2**31 or not 0 <= a.seed < 2**32 or a.patience < 0
            or (a.resolution is not None and not 0 < a.resolution < float("inf"))
            or not 0 < a.step_size <= a.window_size
            or a.min_peaks <= a.k):
        p.error("Check training settings, seeds and window sizes. min-peaks must exceed k.")
    if a.cell_types != ["all"] and not all(x.isdecimal() for x in a.cell_types):
        p.error("Use --cell-types all or provide nonnegative cluster IDs.")
    return a


def run(a):
    import torch
    from .cell_line import run_cells, _device
    from .contact import build_windows
    from .peak_embedding_GCN_per_type import main as peak_main

    root = a.output_dir
    counts = a.data_dir / "count_matrix_filter2.RDS"
    peak_csv = a.data_dir / "peak_embedding.csv"
    metadata = a.data_dir / "metadata_filter.tsv"
    if not counts.is_file() or not peak_csv.is_file():
        raise ValueError("--data-dir must contain count_matrix_filter2.RDS and peak_embedding.csv.")
    with peak_csv.open(encoding="utf-8-sig", newline="") as f:
        if len(next(csv.reader(f), [])) != 17:
            raise ValueError("Expected a peak ID plus 16 feature columns. Retrain legacy TF embeddings.")
    if root.exists() and (not root.is_dir() or any(root.iterdir())):
        raise ValueError(f"Choose a new or empty output directory: {root}")
    use_labels = metadata.is_file() and not a.no_metadata
    device = str(_device(a.device))
    torch.set_num_threads(a.threads)
    root.mkdir(parents=True, exist_ok=True)
    ls, cells, windows, networks = [root / s for s in ("lsi", "cells", "windows", "networks")]
    print("[1/4] Signac LSI", flush=True)
    lsi(counts, ls, metadata if use_labels else None, dims=a.lsi_dims,
        seed=a.lsi_seed, rscript=a.rscript)
    print("[2/4] Cell VGAE and Louvain clustering", flush=True)
    run_cells(ls / "signac_reductions.csv", cells,
              metadata_path=ls / "signac_metadata.tsv" if use_labels else None,
              seed=a.seed, device=device, epochs=a.cell_epochs, resolution=a.resolution)
    print("[3/4] Split counts, combine embeddings and construct windows", flush=True)
    selected = None if a.cell_types == ["all"] else [int(x) for x in a.cell_types]
    ids = build_windows(counts, cells, peak_csv, windows, rscript=a.rscript,
                        window_size=a.window_size, step_size=a.step_size,
                        min_peaks=a.min_peaks, cell_types=selected)
    print("[4/4] Train one peak VGAE per cluster and merge Pearson scores", flush=True)
    options = ["--data-dir", str(windows), "--output-dir", str(networks),
               "--device", device, "--cell-types", "all", "--merge-pairs"]
    for key, value in (("epochs", a.peak_epochs), ("seed", a.seed), ("threads", a.threads),
                       ("min-peaks", a.min_peaks), ("k", a.k), ("patience", a.patience),
                       ("batch-size", a.batch_size)):
        options.extend(["--" + key, str(value)])
    if a.pairs_only:
        options.append("--pairs-only")
    peak_main(options)
    outputs = [f"networks/pairs_{i}.csv.gz" for i in ids]
    if not all((root / name).is_file() for name in outputs):
        raise RuntimeError("Missing one or more predicted networks.")
    report = {k: v for k, v in vars(a).items() if k not in ("data_dir", "output_dir", "rscript")}
    report["resolution"] = json.loads((cells / "cell_metrics.json").read_text(encoding="utf-8"))["resolution"]
    report.update(version=__version__, device=device, clusters=ids, labels_for_evaluation=use_labels,
                  interaction_score="pearson", networks=outputs)
    (root / "pipeline.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Completed {len(ids)} Pearson networks in {networks}", flush=True)


def main(argv=None):
    args = arguments(argv)
    try:
        run(args)
    except ImportError as exc:
        sys.exit(f"Missing model dependency ({exc}). Install with python -m pip install '.[models]'.")
    except (OSError, ValueError, RuntimeError, FloatingPointError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Pipeline failed: {exc}")


if __name__ == "__main__":
    main()
