"""Separate count filtering from the import of externally generated motif results."""
import argparse
import csv
import json
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

from . import __version__
from .cli import HERE, node2vec_versions, train_node2vec
from .mapping import read_mapping, read_vectors, write_links
from .scan import collect_hits, open_text, validate_meme


def _check_paths(args):
    for key, path in vars(args).items():
        if key != "out" and isinstance(path, Path) and not path.is_file():
            raise FileNotFoundError(f"Missing {key}: {path}")
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        raise ValueError(f"Choose a new or empty output directory: {args.out}")
    args.out.mkdir(parents=True, exist_ok=True)


def filter_main():
    p = argparse.ArgumentParser(description="Filter a peak-by-cell RDS matrix before motif discovery.")
    p.add_argument("--counts", type=Path, required=True)
    p.add_argument("--metadata", type=Path, help="Optional cell metadata TSV")
    p.add_argument("--min-peak", type=int, default=10, help="Minimum original row sum")
    p.add_argument("--min-cell", type=int, default=200, help="Minimum original column sum")
    p.add_argument("--out", required=True, type=Path, help="New or empty directory")
    p.add_argument("--rscript", default="Rscript")
    a = p.parse_args()
    if min(a.min_peak, a.min_cell) < 0:
        p.error("Count thresholds cannot be negative")
    try:
        _check_paths(a)
        subprocess.run([a.rscript, "--vanilla", str(HERE / "filter.R"), str(a.counts),
                        str(a.metadata or "-"), str(a.out), str(a.min_peak),
                        str(a.min_cell), "--compact"], check=True)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"Filtering failed: {exc}\n")


def read_bed(path):
    """Keep the filtered matrix order and original coordinate numbers."""
    peaks = []
    with path.open(encoding="utf-8-sig") as f:
        for i, line in enumerate(f, 1):
            fields = line.rstrip("\r\n").split("\t")
            if (len(fields) != 3 or not fields[0] or not fields[1].isdigit()
                    or not fields[2].isdigit() or int(fields[1]) >= int(fields[2])):
                raise ValueError(f"{path}:{i}: expected a three-column, tab-separated BED interval")
            peaks.append(f"{fields[0]}:{fields[1]}-{fields[2]}")
    if not peaks or len(peaks) != len(set(peaks)):
        raise ValueError("BED must contain nonempty, unique peak intervals")
    return peaks


def _observed_ids(path):
    """Archived scans may not have an accompanying query MEME file."""
    with open_text(path) as f:
        rows = (line for line in f if line.strip() and not line.startswith("#"))
        col = next(rows, "").rstrip("\r\n").split("\t").index("motif_id")
        return {line.split("\t", col + 1)[col].strip() for line in rows}


def load_hits(a, peaks):
    mapping = read_mapping(a.jaspar or a.motif_tf, a.tomtom, jaspar_meme=bool(a.jaspar))
    ids = validate_meme(a.motifs) if a.motifs else _observed_ids(a.fimo_tsv)
    if not ids.intersection(mapping):
        raise ValueError("No shared HOMER IDs. Check FIMO motif_id and Tomtom Query_ID.")
    masks, stats = collect_hits(a.fimo_tsv, peaks, "homer", ids)
    # When FIMO ran first, some scanned motifs may have no Tomtom hit.
    # Keep the original motif bit positions, even when restricting to matched motifs.
    matched_bits = sum(1 << i for i, m in enumerate(sorted(ids)) if m in mapping)
    if not any(mask & matched_bits for mask in masks):
        raise ValueError("No FIMO hits on the supplied peaks match a Tomtom query.")
    stats["peaks_with_fimo_hits"] = stats["motif_peaks"]
    stats["peaks_without_tomtom_match"] = sum(
        1 for mask in masks if mask and not (mask & matched_bits)
    )
    if a.matched_only:
        masks = [mask & matched_bits for mask in masks]
        stats["motif_peaks"] = sum(bool(mask) for mask in masks)
    for motif in ids:
        mapping.setdefault(motif, set())
    return mapping, ids, masks, stats


def embed(a):
    if a.workers < 1 or not 0 <= a.seed < 2**32:
        raise ValueError("Use a positive worker count and a seed between 0 and 4294967295")
    _check_paths(a)
    worker = node2vec_versions() if a.save_report and not a.tf_vectors else None
    peaks = read_bed(a.bed)
    mapping, ids, masks, stats = load_hits(a, peaks)
    # Only files in this private staging directory are temporary. All inputs are read-only.
    with TemporaryDirectory(prefix=".pctsnet-", dir=a.out) as tmp:
        work = Path(tmp)
        vectors = a.tf_vectors or work / "node2vec_embeddings.txt"
        if not a.tf_vectors:
            train_node2vec(a.ppi, vectors, a.seed, a.workers)
        order, stats["ppi_unique_edges"], dim = read_vectors(vectors, a.ppi)
        if dim != 16:
            raise ValueError("pctsnet-run requires 16-dimensional TF vectors")
        stats.update(write_links(work, peaks, masks, mapping, ids, order, save_links=a.save_links))
        subprocess.run([a.rscript, "--vanilla", str(HERE / "finish.R"), str(work),
                        "--compact", str(a.filtered_counts), str(a.bed), str(vectors),
                        str(a.metadata or "-")], check=True)
        with (work / "matrix_stats.tsv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key, value = row["metric"], int(float(row["value"]))
                if key in stats and stats[key] != value:
                    raise ValueError(f"Python and R disagree for {key}")
                stats[key] = value
        files = ["count_matrix_filter2.RDS", "peak_embedding.csv"]
        if a.metadata:
            files.append("metadata_filter.tsv")
        if a.save_links:
            files.extend(["peak_TF.tsv.gz", "motif_to_TF.tsv"])
        if a.save_report:
            r_versions = (work / "R_versions.txt").read_text(encoding="utf-8").splitlines()
            versions = {"python": platform.python_version(), "pctsnet-preprocess": __version__,
                        **dict(zip(("R", "Matrix", "data.table"), r_versions))}
            if worker:
                versions["node2vec_environment"] = worker
            report = {
                "mode": "homer", "scan": "external", "matched_only": a.matched_only,
                "versions": versions, "counts": stats,
                "inputs": {k: v.name for k, v in vars(a).items() if k != "out" and isinstance(v, Path)},
                "vectors": "archived" if a.tf_vectors else "trained",
                "training": None if a.tf_vectors else {"seed": a.seed, "workers": a.workers},
            }
            (work / "run.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
            files.append("run.json")
        for name in files:
            (work / name).rename(a.out / name)
    print(f"Ready for pctsnet-run: {a.out}")


def resolve_inputs(a):
    """Use the outputs of the documented steps unless an individual path was supplied."""
    root = a.work_dir
    if root is not None:
        if not root.is_dir():
            raise FileNotFoundError(f"Missing work directory: {root}")
        a.filtered_counts = a.filtered_counts or root / "count_matrix_filter.RDS"
        a.bed = a.bed or root / "peak.bed"
        a.fimo_tsv = a.fimo_tsv or root / "fimo_scan" / "fimo.tsv"
        a.tomtom = a.tomtom or root / "tomtom_result" / "tomtom.tsv"
        if not a.metadata and (root / "metadata_filter.tsv").is_file():
            a.metadata = root / "metadata_filter.tsv"
        if not a.motifs and (root / "homerMotifs.all.meme").is_file():
            a.motifs = root / "homerMotifs.all.meme"
    for key in ("filtered_counts", "bed", "fimo_tsv", "tomtom"):
        if getattr(a, key) is None:
            raise ValueError(f"Provide --work-dir or --{key.replace('_', '-')}")
    del a.work_dir
    return a


def embed_main():
    p = argparse.ArgumentParser(description="Build peak features from filtered counts, FIMO and Tomtom.")
    p.add_argument("--work-dir", type=Path, help="Directory containing the filter, FIMO and Tomtom outputs")
    p.add_argument("--filtered-counts", type=Path, help="RDS written by pctsnet-filter")
    p.add_argument("--bed", type=Path, help="BED in filtered matrix row order")
    p.add_argument("--metadata", type=Path, help="Aligned metadata_filter.tsv")
    p.add_argument("--fimo-tsv", type=Path, help="FIMO genomic hits")
    p.add_argument("--tomtom", type=Path, help="Tomtom query-to-target TSV")
    p.add_argument("--motifs", type=Path, help="Query MEME file used for FIMO")
    names = p.add_mutually_exclusive_group(required=True)
    names.add_argument("--jaspar", type=Path, help="Tomtom target MEME file with TF names")
    names.add_argument("--motif-tf", type=Path, help="Alternative MOTIF ID TF annotation file")
    p.add_argument("--ppi", type=Path, required=True, help="Two-column protein interaction table")
    p.add_argument("--tf-vectors", type=Path, help="Reuse existing 16-dimensional Word2Vec text vectors")
    p.add_argument("--seed", type=int, default=4500)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--matched-only", action="store_true", help="Only retain hits with a Tomtom match")
    p.add_argument("--save-links", action="store_true", help="Also save motif-to-TF and peak-to-TF tables")
    p.add_argument("--save-report", action="store_true", help="Also save counts and software versions to run.json")
    p.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    p.add_argument("--rscript", default="Rscript")
    a = p.parse_args()
    try:
        embed(resolve_inputs(a))
    except (OSError, ValueError, KeyError, IndexError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"Peak embedding failed: {exc}\n")
