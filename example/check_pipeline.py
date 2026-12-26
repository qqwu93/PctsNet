"""Verify every predicted cluster in the synthetic demo. Use only trusted outputs."""
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import sparse


def check(root):
    root = Path(root)
    info = json.loads((root / "pipeline.json").read_text(encoding="utf-8"))
    clusters = pd.read_csv(root / "cells/cell_clusters.tsv", sep="\t", index_col=0)
    lsi = root / "lsi"
    assert {p.name for p in lsi.iterdir()} == {"signac_reductions.csv", "signac_metadata.tsv"}
    reductions = pd.read_csv(lsi / "signac_reductions.csv", index_col=0)
    metadata = pd.read_csv(lsi / "signac_metadata.tsv", sep="\t", index_col=0)
    assert reductions.index.equals(clusters.index) and metadata.index.equals(clusters.index)
    # Check the RDS-based window inputs against the demo's independent CSV export.
    counts = pd.read_csv(root.parent / "preprocessed/count_matrix_filter2.csv", index_col=0)
    folder = root / "windows"
    networks = root / "networks"
    ids = sorted(clusters.cluster.unique().tolist())
    assert ids and ids == info["clusters"] and info["interaction_score"] == "pearson"
    assert counts.shape == (120, 64) and list(counts.columns) == list(clusters.index)
    assert not list(networks.glob("decoder*"))
    assert sorted(x.name for x in networks.glob("pairs_*.csv.gz")) == sorted(
        f"pairs_{i}.csv.gz" for i in ids
    )
    for cid in ids:
        names = pd.read_csv(folder / f"cells_{cid}.tsv", sep="\t").cell_id.tolist()
        assert names == clusters.index[clusters.cluster == cid].tolist()
        sub = sparse.load_npz(folder / f"counts_{cid}.npz")
        np.testing.assert_array_equal(sub.toarray(), counts[names].to_numpy())
        combined = pd.read_pickle(folder / f"combined_{cid}.pkl")
        assert combined.shape == (120, 80) and combined.index.equals(counts.index)
        # Recompute every score from the window embeddings independently.
        results = pd.read_pickle(networks / f"results_{cid}.pkl")
        expected = {}
        assert [len(row[0]) for row in results] == [112, 64]
        for embedding, *_ in results:
            corr = np.corrcoef(embedding.to_numpy(dtype=float))
            for i, j in zip(*np.triu_indices(len(embedding), k=1)):
                key = tuple(sorted((embedding.index[i], embedding.index[j])))
                expected.setdefault(key, []).append(corr[i, j])
        assert len(expected) == 6692
        assert sum(len(s) == 2 for s in expected.values()) == 1540
        with gzip.open(networks / f"pairs_{cid}.csv.gz", "rt", encoding="utf-8", newline="") as stream:
            rows = csv.DictReader(stream)
            assert rows.fieldnames == ["peak1", "peak2", "pearson", "n_windows"]
            for row in rows:
                scores = expected.pop((row["peak1"], row["peak2"]))
                assert len(scores) == int(row["n_windows"])
                mean = np.mean(scores)
                if np.isnan(mean):
                    assert row["pearson"] == "NA"
                else:
                    assert abs(mean - float(row["pearson"])) < 1e-10
        assert not expected
    print(f"PASS: 64 cells, 120 peaks, {len(ids)} predicted clusters, "
          "6,692 distinct Pearson-scored pairs per cluster, 1,540 shared by two windows.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run this test without Python's -O flag.")
    check(sys.argv[1])
