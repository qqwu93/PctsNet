"""Check cell-to-peak aggregation, ID alignment and genomic windows."""

from importlib.util import find_spec
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory
import unittest

import numpy as np

if not all(find_spec(pkg) for pkg in ("pandas", "scipy", "sklearn")):
    raise unittest.SkipTest("Install the optional model dependencies to test peak windows.")

import pandas as pd
from scipy import sparse

from pctsnet_preprocess.contact import build_windows, contact_main, layout, mean_accessible
from pctsnet_preprocess.slide_window_distance import main as windows_main


class ContactTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "windows"
        self.counts = self.root / "count_matrix_filter2.csv"
        self.peaks = self.root / "peak_embedding.csv"
        self.cells = ["001", "NA", "1", "x.a", "x-a"]
        self.ids = ["chr2:220-225", "chr1:110-117", "chr1:10-16", "chr2:120-124",
                    "chr1:60-63", "chr1:60-77"]
        self.raw = np.array([[9, 0, 1, 3, 0], [0, 5, 7, 1, 4], [0, 3, 0, 0, 0],
                             [2, 0, 0, 0, 0], [1, 0, 0, 0, 2], [2, 0, 5, 6, 0]])
        # The first cell-vector coordinates are 2, 8, 6, 4, 10 in count-matrix order.
        self.z = np.arange(64)[None, :] + np.array([2, 8, 6, 4, 10])[:, None]
        self.v = np.arange(16)[None, :] + np.array([9, 4, 2, 8, 7, 3])[:, None]
        pd.DataFrame(self.raw, index=self.ids, columns=self.cells).to_csv(self.counts, index_label="peak")
        # Deliberately permute all three tables independently.
        pd.DataFrame({"cluster": [7, 2, 7, 2, 2]}, index=self.cells).iloc[[4, 2, 0, 1, 3]].to_csv(
            self.root / "cell_clusters.tsv", index_label="cell_id", sep="\t")
        pd.DataFrame(self.z, index=self.cells).iloc[[1, 3, 0, 4, 2]].to_csv(
            self.root / "cell_embeddings.csv", index_label="cell_id")
        pd.DataFrame(self.v, index=self.ids).iloc[[5, 0, 2, 4, 3, 1]].to_csv(
            self.peaks, index_label="peak")

    def build(self, **kwargs):
        return build_windows(self.counts, self.root, self.peaks, self.out,
                             window_size=100, step_size=50, min_peaks=2, **kwargs)

    def test_presence_mean_and_zero_coverage(self):
        # Counts of 9 and 1 must have equal influence. A peak absent from
        # the selected cells has a raw zero vector before standardization.
        sub = sparse.csr_matrix(self.raw[:, [0, 2]])
        means = mean_accessible(sub, self.z[[0, 2]])
        np.testing.assert_array_equal(means[:, 0], [4, 6, 0, 2, 2, 4])
        np.testing.assert_array_equal(means[2], np.zeros(64))
        np.testing.assert_array_equal(means[0], (self.z[0] + self.z[2]) / 2)

    def test_id_alignment_sparse_counts_and_combined_features(self):
        self.assertEqual(self.build(), [2, 7])
        peak_ids = pd.read_csv(self.out / "peak_ids.tsv", sep="\t")["peak"].tolist()
        self.assertEqual(peak_ids, self.ids)
        for group, idx in [(2, [1, 3, 4]), (7, [0, 2])]:
            cell_ids = pd.read_csv(self.out / f"cells_{group}.tsv", sep="\t", dtype=str,
                                   keep_default_na=False)["cell_id"].tolist()
            self.assertEqual(cell_ids, [self.cells[j] for j in idx])
            sub = sparse.load_npz(self.out / f"counts_{group}.npz").toarray()
            np.testing.assert_array_equal(sub, self.raw[:, idx])
            frame = pd.read_pickle(self.out / f"combined_{group}.pkl")
            self.assertEqual(frame.index.tolist(), self.ids)
            self.assertEqual(frame.shape, (len(self.ids), 80))
            self.assertEqual(frame.columns[[0, 63, 64, 79]].tolist(),
                             ["cell_1", "cell_64", "peak_1", "peak_16"])
            means = np.zeros((len(self.ids), 64))
            for i, row in enumerate(sub):
                if row.any():
                    means[i] = self.z[idx][row > 0].mean(axis=0)
            expected = np.column_stack((means, self.v))
            expected = (expected - expected.mean(axis=0)) / expected.std(axis=0)
            np.testing.assert_allclose(frame.to_numpy(), expected, atol=1e-6)

    def test_closed_chromosome_windows_and_distances(self):
        self.assertEqual(self.build(cell_types=[7]), [7])
        self.assertFalse((self.out / "2_windows.pkl").exists())
        summary = pd.read_csv(self.out / "windows.tsv", sep="\t")
        self.assertEqual(summary["chromosome"].tolist(), ["chr1", "chr1", "chr2"])
        self.assertEqual(summary["start"].tolist(), [10, 60, 120])
        self.assertEqual(summary["end"].tolist(), [110, 160, 220])
        with (self.out / "7_windows.pkl").open("rb") as f:
            frames = pickle.load(f)
        with (self.out / "7_distances.pkl").open("rb") as f:
            weights = pickle.load(f)
        full = pd.read_pickle(self.out / "combined_7.pkl")
        self.assertEqual((len(frames), len(weights)), (3, 3))
        for i, idx in enumerate(([2, 4, 5, 1], [4, 5, 1], [3, 0])):
            pd.testing.assert_frame_equal(frames[i], full.iloc[idx])
            starts = [int(self.ids[j].split(":")[1].split("-")[0]) for j in idx]
            ref = [[max(1, abs(a - b)) ** -0.75 for b in starts] for a in starts]
            np.testing.assert_allclose(weights[i], ref)
        self.assertEqual(weights[0][1, 2], 1.0)  # Distinct peaks with the same start.

    def test_two_commands_preserve_original_windows_and_cluster_ids(self):
        combined = self.root / "combined"
        split = self.root / "split"
        inputs = ["--counts", str(self.counts), "--cells-dir", str(self.root),
                  "--peak-embedding", str(self.peaks)]
        settings = ["--window-size", "100", "--step-size", "50", "--min-peaks", "2"]
        contact_main(inputs + ["--out", str(combined)])
        self.assertFalse(list(combined.glob("*_windows.pkl")))
        windows_main(["--combined-dir", str(combined), "--out", str(split)] + settings)
        windows_main(inputs + ["--out", str(self.out)] + settings)
        for name in ("windows.tsv", "cluster_summary.tsv"):
            self.assertEqual((split / name).read_bytes(), (self.out / name).read_bytes())
        for cid in (2, 7):
            for suffix in ("windows", "distances"):
                name = f"{cid}_{suffix}.pkl"
                actual, expected = (pd.read_pickle(root / name) for root in (split, self.out))
                self.assertEqual(len(actual), len(expected))
                for a, b in zip(actual, expected):
                    if suffix == "windows":
                        pd.testing.assert_frame_equal(a, b)
                    else:
                        np.testing.assert_array_equal(a, b)

    def test_mismatched_ids_rejected_before_writing(self):
        for file, old, kind in [("cell_clusters.tsv", "x-a", "Cluster cell"),
                                ("cell_embeddings.csv", "001", "Embedding cell"),
                                ("peak_embedding.csv", self.ids[2], "Peak")]:
            with self.subTest(file=file):
                path = self.root / file
                original = path.read_text(encoding="utf-8")
                path.write_text(original.replace(old, "wrong_id", 1), encoding="utf-8")
                try:
                    with self.assertRaisesRegex(ValueError, kind + " IDs disagree"):
                        self.build()
                    self.assertFalse(self.out.exists())
                finally:
                    path.write_text(original, encoding="utf-8")

    def test_bad_coordinates_and_duplicate_cells_rejected(self):
        with self.assertRaisesRegex(ValueError, "Invalid peak ID"):
            list(layout(["chr2:30-10"]))
        with self.assertRaisesRegex(ValueError, "step"):
            list(layout(self.ids, window_size=20, step_size=30))
        header = self.counts.read_text(encoding="utf-8").replace(",001,", ",1,", 1)
        self.counts.write_text(header, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "unique"):
            self.build()
        self.assertFalse(self.out.exists())
