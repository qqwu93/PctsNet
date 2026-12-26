"""Small, CPU-only tests for the per-cluster Pearson workflow."""
import csv
import gzip
from importlib.util import find_spec
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory
import unittest

import numpy as np

if not all(find_spec(pkg) for pkg in ("torch", "pandas", "sklearn")):
    raise unittest.SkipTest("Install the optional model dependencies to test peak interactions.")

import pandas as pd
import torch

from pctsnet_preprocess import peak_embedding_GCN_per_type as peak


class PeakInteractionTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_unordered_pair_mean_and_missing_score(self):
        dest = self.root / "pairs.csv.gz"
        with peak.PairWriter(dest) as writer:
            writer.add(["B", "A", "C"], np.array([[1, .75, .5], [.75, 1, 0], [.5, 0, 1]]))
            writer.add(["A", "B"], np.array([[1, -.25], [-.25, 1]]))
            writer.add(["C", "B"], np.array([[1, np.nan], [np.nan, 1]]))
        with gzip.open(dest, "rt", newline="", encoding="utf-8") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows, [
            ["peak1", "peak2", "pearson", "n_windows"],
            ["A", "B", "0.25", "2"], ["A", "C", "0.0", "1"], ["B", "C", "NA", "2"],
        ])

    def test_inference_returns_only_embeddings(self):
        model = peak.SharedVGAE(3, {"hidden": 8, "latent": 4, "math_mode": "legacy"})
        model.eval()
        out = model(torch.ones((1, 6, 3)), torch.eye(6).unsqueeze(0))
        self.assertEqual(set(out), {"z"})
        self.assertEqual(tuple(out["z"].shape), (1, 6, 4))

    def test_all_clusters_default_output_and_checkpoint(self):
        self.addCleanup(torch.set_num_threads, torch.get_num_threads())
        rng = np.random.default_rng(28)
        ids = [f"chr1:{i * 100}-{i * 100 + 40}" for i in range(42)]
        for cluster in (0, 2):
            frame = pd.DataFrame(rng.normal(size=(42, 17 + cluster)), index=ids)
            windows = [frame.iloc[:31], frame.iloc[10:]]
            distances = []
            for window in windows:
                starts = np.arange(len(window)) * 100
                distances.append(np.maximum(1, np.abs(np.subtract.outer(starts, starts))) ** -.75)
            for suffix, value in (("windows", windows), ("distances", distances)):
                with (self.root / f"{cluster}_{suffix}.pkl").open("wb") as f:
                    pickle.dump(value, f)

        args = ["--data-dir", str(self.root), "--device", "cpu", "--threads", "1"]
        out = self.root / "model"
        peak.main(args + ["--output-dir", str(out), "--epochs", "1"])
        self.assertFalse(list(out.glob("*decoder*")))
        for cluster in (0, 2):
            pairs = pd.read_csv(out / f"pairs_{cluster}.csv.gz")
            self.assertEqual(list(pairs), ["peak1", "peak2", "pearson", "n_windows"])
            self.assertEqual(len(pairs), 31 * 30 // 2 + 32 * 31 // 2 - 21 * 20 // 2)
            self.assertEqual((pairs["n_windows"] == 2).sum(), 21 * 20 // 2)
            with (out / f"results_{cluster}.pkl").open("rb") as f:
                results = pickle.load(f)
            self.assertEqual(len(results), 2)
            for z, corr, _, _, _, _ in results:
                pd.testing.assert_frame_equal(corr, z.T.corr(method="pearson"))
            row = pairs[(pairs.peak1 == ids[10]) & (pairs.peak2 == ids[11])].iloc[0]
            expected = np.mean([r[1].loc[ids[10], ids[11]] for r in results])
            self.assertAlmostEqual(row.pearson, expected)
            metrics = pd.read_csv(out / f"metrics_{cluster}.csv")
            self.assertIn("pearson_roc_auc", metrics)
            self.assertIn("pearson_ap", metrics)

        replay = self.root / "replay"
        peak.main(args + ["--output-dir", str(replay), "--pairs-only", "--merge-pairs",
                          "--checkpoint", str(out / "model_2.pt")])
        self.assertFalse(list(replay.glob("*.pkl")))
        self.assertFalse((replay / "pairs_0.csv.gz").exists())
        pd.testing.assert_frame_equal(pd.read_csv(out / "pairs_2.csv.gz"),
                                      pd.read_csv(replay / "pairs_2.csv.gz"), check_exact=True)
