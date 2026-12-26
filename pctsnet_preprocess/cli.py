"""Command line for the PctsNet preprocessing stage."""
import argparse
import csv
import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

from . import __version__
from .mapping import read_mapping, read_vectors, write_links
from .scan import collect_hits, prepare_fasta, run_fimo, validate_meme

HERE = Path(__file__).resolve().parent


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--counts", type=Path, required=True, help="RDS count matrix, peaks by cells")
    p.add_argument("--metadata", type=Path, help="TSV with cell IDs in the first column")
    p.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    p.add_argument("--min-peak", type=int, default=10, help="Minimum original row sum")
    p.add_argument("--min-cell", type=int, default=200, help="Minimum original column sum")
    p.add_argument("--mode", choices=["jaspar", "homer"], default="jaspar",
                   help="Use direct JASPAR IDs or the historical HOMER/Tomtom ID map")
    p.add_argument("--motif-tf", type=Path, required=True, help="MOTIF ID TF name map")
    p.add_argument("--motifs", type=Path, help="MEME probability matrices, required for fresh FIMO")
    p.add_argument("--tomtom", type=Path, help="Tomtom TSV, required only for HOMER mode")
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--peak-fasta", type=Path, help="FASTA with chr:start-end headers")
    source.add_argument("--genome", type=Path, help="Genome FASTA with adjacent .fai")
    source.add_argument("--fimo-tsv", type=Path, help="Reuse a complete fimo.tsv instead of rescanning")
    p.add_argument("--coordinates", choices=["bed", "closed"], default="bed",
                   help="For extracting/validating fresh sequences: BED [start,end) or 1-based closed")
    p.add_argument("--threshold", type=float, help="FIMO p-value cutoff, omitted uses FIMO default")
    p.add_argument("--max-stored-scores", type=int, help="Override FIMO hit storage limit")
    p.add_argument("--fimo", default="fimo", help="MEME Suite FIMO executable")
    p.add_argument("--rscript", default="Rscript", help="Rscript executable")
    p.add_argument("--ppi", type=Path, required=True, help="Unweighted protein1 protein2 edge list")
    p.add_argument("--tf-vectors", type=Path, help="Reuse text word2vec vectors for the supplied PPI")
    p.add_argument("--seed", type=int, default=4500, help="Random walk and skip-gram seed")
    p.add_argument("--workers", type=int, default=1, help="Node2Vec workers, use one for reproducibility")
    return p


def sha256(path):
    dig = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            dig.update(chunk)
    return dig.hexdigest()


def validate(a):
    if (a.mode == "homer") != bool(a.tomtom):
        raise ValueError("Use --tomtom only and always with --mode homer")
    if a.min_peak < 0 or a.min_cell < 0 or a.workers < 1 or not 0 <= a.seed < 2**32:
        raise ValueError("Check thresholds, worker count and seed")
    if not a.fimo_tsv and not a.motifs:
        raise ValueError("Scanning requires --motifs with MEME matrices")
    if a.threshold is not None and not (0 < a.threshold <= 1):
        raise ValueError("FIMO threshold must be in (0,1]")
    if a.max_stored_scores is not None and a.max_stored_scores <= 0:
        raise ValueError("--max-stored-scores must be positive")
    if a.fimo_tsv and (a.threshold is not None or a.max_stored_scores is not None):
        raise ValueError("FIMO options cannot be applied to archived hits")
    inputs = {k: v for k, v in vars(a).items() if isinstance(v, Path) and k != "out"}
    if a.genome:
        inputs["genome_index"] = Path(str(a.genome) + ".fai")
    for key, path in inputs.items():
        if not path.is_file():
            raise FileNotFoundError(f"Missing {key}: {path}")
    if not shutil.which(a.rscript):
        raise FileNotFoundError("Rscript unavailable. Pass --rscript /path/to/Rscript")
    if not a.fimo_tsv and not shutil.which(a.fimo):
        raise FileNotFoundError("FIMO is not on PATH. Use MEME Suite, or supply --fimo-tsv for saved hits.")
    if a.out.exists() and (not a.out.is_dir() or any(a.out.iterdir())):
        raise ValueError(f"Refusing to overwrite nonempty output: {a.out}")
    return inputs


def _node2vec_process(args, seed, *, capture=False):
    """Launch the installed trainer script using the Node2Vec environment."""
    python = os.environ.get("PCTSNET_NODE2VEC_PYTHON")
    if not python:
        # Older single-environment installations include node2vec in the main package.
        if sys.version_info >= (3, 13):
            raise ValueError(
                "Run 'conda env create -f environment-node2vec.yml' and set "
                "PCTSNET_NODE2VEC_PYTHON to its Python 3.12 executable. See README.md."
            )
        python = sys.executable
    env = dict(os.environ, PYTHONHASHSEED=str(seed), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    # Keep the repository's node2vec.py and main-environment packages off sys.path.
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    return subprocess.run(
        [python, "-s", str(HERE / "train_vectors.py"), *args], env=env, check=True,
        stdout=subprocess.PIPE if capture else None, text=True,
    )


def node2vec_versions():
    return json.loads(_node2vec_process(["--check"], 0, capture=True).stdout)


def train_node2vec(ppi, vectors, seed, workers):
    _node2vec_process([str(ppi), str(vectors), str(seed), str(workers)], seed)


def node2vec_main():
    """Train 16-dimensional TF embeddings directly from a PPI edge list."""
    p = argparse.ArgumentParser(description=node2vec_main.__doc__,
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--ppi", type=Path, default=Path("protein_protein.txt"),
                   help="Two-column PPI file with protein1 and protein2 headers")
    p.add_argument("--out", type=Path, default=Path("node2vec_embeddings.txt"),
                   help="New Word2Vec text file")
    p.add_argument("--seed", type=int, default=4500, help="Training seed")
    p.add_argument("--workers", type=int, default=1, help="Use one for reproducibility")
    p.add_argument("--check", action="store_true", help="Print the worker's versions without training")
    args = p.parse_args()
    if args.check:
        try:
            print(json.dumps(node2vec_versions(), indent=2))
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            p.exit(1, f"Node2Vec environment check failed: {exc}\n")
        return
    if not args.ppi.is_file():
        p.error(f"Missing PPI file: {args.ppi}. Supply the input path with --ppi.")
    if args.out.exists():
        p.error(f"Output already exists. Choose a new --out path: {args.out}")
    if not 0 <= args.seed < 2**32 or args.workers < 1:
        p.error("Provide a seed from 0 to 4294967295 and a positive number of workers.")
    try:
        train_node2vec(args.ppi, args.out, args.seed, args.workers)
    except (OSError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"Node2Vec training failed: {exc}\n")


def run(a):
    inputs = validate(a)
    # Check the worker before creating output files or starting a motif scan.
    worker_versions = None if a.tf_vectors else node2vec_versions()
    mapping = read_mapping(a.motif_tf, a.tomtom)
    ids = validate_meme(a.motifs, mapping) if a.motifs else set(mapping)
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    print("[1/5] Filtering the original count matrix", flush=True)
    subprocess.run([a.rscript, "--vanilla", str(HERE / "filter.R"), str(a.counts),
                    str(a.metadata or "-"), str(out), str(a.min_peak), str(a.min_cell)], check=True)
    peaks = (out / "peak_filter.txt").read_text(encoding="utf-8").splitlines()
    if a.fimo_tsv:
        print("[2/5] Reading saved FIMO hits", flush=True)
        hits = a.fimo_tsv
    else:
        print("[2/5] Preparing peak sequences and running MEME Suite FIMO", flush=True)
        fasta = out / "scan.fa"
        prepare_fasta(peaks, fasta, a.mode, a.coordinates, a.peak_fasta, a.genome)
        hits = run_fimo(a, fasta)
    masks, info = collect_hits(hits, peaks, a.mode, ids)
    print(f"      {info['fimo_hits']:,} hits, {info['motif_peaks']:,} motif-positive peaks", flush=True)
    vectors = out / "node2vec_embeddings.txt"
    if a.tf_vectors:
        print("[3/5] Checking archived TF vectors against the PPI", flush=True)
        shutil.copyfile(a.tf_vectors, vectors)
    else:
        print("[3/5] Training Node2Vec on the supplied PPI", flush=True)
        train_node2vec(a.ppi, vectors, a.seed, a.workers)
    order, info["ppi_unique_edges"], info["embedding_dim"] = read_vectors(vectors, a.ppi)
    if not a.tf_vectors and info["embedding_dim"] != 16:
        raise ValueError("The trained Node2Vec vectors must be 16-dimensional.")
    print(f"      {len(order)} TF vectors, {info['embedding_dim']} dimensions", flush=True)
    print("[4/5] Linking motifs to unique TFs at each peak", flush=True)
    info.update(write_links(out, peaks, masks, mapping, ids, order))
    print("[5/5] Summing TF vectors and writing aligned RDS and CSV results", flush=True)
    subprocess.run([a.rscript, "--vanilla", str(HERE / "finish.R"), str(out)], check=True)
    with (out / "matrix_stats.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key, value = row["metric"], int(float(row["value"]))
            if key in info and info[key] != value:
                raise ValueError(f"Python and R disagree for {key}")
            info[key] = value
    # Keep only portable names and digests, not machine-specific home directories.
    r_versions = (out / "R_versions.txt").read_text(encoding="utf-8").splitlines()
    packages = {}
    for name in ("networkx", "numpy", "scipy"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pass
    versions = {"python": platform.python_version(), "pctsnet-preprocess": __version__,
                **dict(zip(("R", "Matrix", "data.table"), r_versions)), **packages}
    if worker_versions:
        versions["node2vec"] = worker_versions["node2vec"]
        versions["gensim"] = worker_versions["gensim"]
        versions["node2vec_environment"] = worker_versions
    if not a.fimo_tsv:
        v = subprocess.run([a.fimo, "--version"], capture_output=True, text=True)
        versions["fimo"] = (v.stdout or v.stderr).strip().splitlines()[:1]
    report = {
        "mode": a.mode, "scan": "archived" if a.fimo_tsv else "FIMO",
        "coordinates_for_new_scan": None if a.fimo_tsv else a.coordinates,
        "fimo_threshold_option": a.threshold, "fimo_max_stored_scores_option": a.max_stored_scores,
        "min_peak": a.min_peak, "min_cell": a.min_cell, "motif_ids_available": len(ids),
        "vectors": "archived" if a.tf_vectors else "trained",
        "training": None if a.tf_vectors else {"seed": a.seed, "workers": a.workers,
            "dimensions": info["embedding_dim"], "walk_length": 80, "num_walks": 10, "window": 5,
            "epochs": 5, "min_count": 1, "p": 1, "q": 1, "sg": 1},
        "versions": versions, "counts": info,
        "inputs": {k: {"file": v.name, "sha256": sha256(v)} for k, v in inputs.items()},
        "output_sha256": {n: sha256(out / n) for n in
            ("count_matrix_filter2.RDS", "peak_embedding.csv", "node2vec_embeddings.txt", "peak_TF.tsv.gz")},
    }
    (out / "run.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Success: {out / 'peak_embedding.csv'}", flush=True)


def main():
    p = parser()
    args = p.parse_args()
    try:
        run(args)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"Preprocessing failed: {exc}\n")
