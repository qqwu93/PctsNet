#!/usr/bin/env python3
"""Build the PBMC 10K loom from the four files exported by filter_barcode.R."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import loompy
import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_matrix


def read_column(path: Path, delimiter: str) -> list[str]:
    """Read a headerless annotation column without dropping or reordering rows."""
    values = []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for number, row in enumerate(csv.reader(handle, delimiter=delimiter), 1):
            if len(row) != 1 or not row[0].strip():
                raise ValueError(f"{path}, row {number}: expected one nonempty value")
            values.append(row[0])
    return values


def create_loom(matrix_path: Path, genes_path: Path, cells_path: Path,
                cluster_path: Path, output: Path) -> None:
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")

    genes = read_column(genes_path, "\t")
    cells = read_column(cells_path, "\t")
    labels = read_column(cluster_path, ",")
    if len(cells) != len(set(cells)):
        raise ValueError("Cell barcodes must be unique")
    if len(labels) != len(cells):
        raise ValueError(f"Found {len(labels)} cluster labels for {len(cells)} barcodes")
    try:
        clusters = np.asarray(labels, dtype=np.int64)
    except ValueError as exc:
        raise ValueError("Expected one integer cluster label per line without a header") from exc

    # The input already has genes in rows and cells in columns. Keep it sparse.
    matrix = csc_matrix(mmread(matrix_path))
    if matrix.shape != (len(genes), len(cells)):
        raise ValueError(
            f"Matrix shape {matrix.shape} does not match {len(genes)} genes "
            f"and {len(cells)} barcodes"
        )
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ValueError("The RNA matrix must contain finite, nonnegative counts")

    output.parent.mkdir(parents=True, exist_ok=True)
    # Publish the file only after loompy finishes writing all three attributes.
    with TemporaryDirectory(dir=output.parent) as temp:
        path = Path(temp) / "cells.loom"
        loompy.create(
            filename=str(path),
            layers={"": matrix},
            row_attrs={"Gene": np.asarray(genes, dtype=object)},
            col_attrs={"CellID": np.asarray(cells, dtype=object), "cluster": clusters},
        )
        path.rename(output)
    print(f"Wrote {output} ({len(genes):,} genes x {len(cells):,} cells)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path, help="sub_rna.mtx")
    parser.add_argument("genes", type=Path, help="sub_genes.tsv")
    parser.add_argument("barcodes", type=Path, help="sub_barcodes.tsv")
    parser.add_argument("clusters", type=Path, help="sub_cluster.csv")
    parser.add_argument("output", nargs="?", type=Path,
                        help="Default: pbmc_10k.loom next to the input matrix")
    args = parser.parse_args()
    output = args.output or args.matrix.with_name("pbmc_10k.loom")
    try:
        create_loom(args.matrix, args.genes, args.barcodes, args.clusters, output)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
