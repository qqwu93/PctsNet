import csv
import json
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, skipUnless
from unittest.mock import patch

import numpy as np


@skipUnless(all(find_spec(name) for name in ("torch", "sklearn", "community")),
            "Cell clustering dependencies are unavailable")
class CellModelTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ids = ["001", "A.B", "A-B", "NA"] + [f"cell_{i}" for i in range(20)]
        self.lsi = self.root / "lsi.csv"
        self.data = np.random.RandomState(411).normal(size=(len(self.ids), 4))
        with self.lsi.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["cell_id", "LSI_1", "LSI_2", "LSI_3", "LSI_4"])
            writer.writerows([[cell, *vec] for cell, vec in zip(self.ids, self.data)])

    def test_signac_directory_cli_and_output_order(self):
        from pctsnet_preprocess import cell_line

        source = self.root / "stages" / "lsi"
        source.mkdir(parents=True)
        self.lsi.rename(source / "signac_reductions.csv")
        with (source / "signac_metadata.tsv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["cell_id", "label"])
            writer.writerows((self.ids[i], "AB"[i % 2]) for i in reversed(range(len(self.ids))))
        out = self.root / "stages" / "cells"
        z = np.zeros((len(self.ids), 64))
        clusters = np.arange(len(self.ids)) % 2
        z[:, 0] = clusters
        with patch.object(cell_line, "train_cells", return_value=(z, [], [], [])) as train, \
                patch.object(cell_line, "cluster_cells", return_value=clusters), \
                patch.object(cell_line.torch, "set_num_threads"):
            cell_line.main(["--data-dir", str(source), "--out", str(out), "--device", "cpu"])
        np.testing.assert_allclose(train.call_args.args[0], self.data)
        self.assertEqual({p.name for p in out.iterdir()}, {
            "cell_clusters.tsv", "cell_embeddings.csv", "cell_training.csv", "cell_metrics.json",
        })
        for name, sep in (("cell_clusters.tsv", "\t"), ("cell_embeddings.csv", ",")):
            with (out / name).open(encoding="utf-8") as f:
                self.assertEqual([row["cell_id"] for row in csv.DictReader(f, delimiter=sep)], self.ids)
        self.assertEqual(json.loads((out / "cell_metrics.json").read_text())["ARI"], 1.0)

    def test_directory_needs_both_files_and_rejects_mixed_options(self):
        from pctsnet_preprocess import cell_line

        self.lsi.rename(self.root / "signac_reductions.csv")
        args = ["--data-dir", str(self.root), "--out", str(self.root / "cells")]
        with patch.object(cell_line, "run_cells") as run, patch("sys.stderr"):
            for extra in ([], ["--metadata", "other.tsv"], ["--lsi", "other.csv"]):
                with self.subTest(extra=extra), self.assertRaises(SystemExit) as error:
                    cell_line.main(args + extra)
                self.assertEqual(error.exception.code, 2)
            run.assert_not_called()

    def test_explicit_signac_paths_remain_supported(self):
        from pctsnet_preprocess import cell_line

        with patch.object(cell_line, "run_cells") as run, patch.object(cell_line.torch, "set_num_threads"):
            cell_line.main(["--signac-reductions", "a.csv", "--signac-metadata", "b.tsv",
                            "--out", "cells"])
            self.assertEqual(run.call_args.args, (Path("a.csv"), Path("cells")))
            self.assertEqual(run.call_args.kwargs["metadata_path"], Path("b.tsv"))

    def test_resolution_uses_lsi_rows_unless_overridden(self):
        from pctsnet_preprocess import cell_line, pipeline

        args = pipeline.arguments(["--data-dir", "input", "--out", "output"])
        self.assertIsNone(args.resolution)
        for n, override, expected in ((999, None, 1.2), (1000, None, 2.0),
                                      (1001, None, 2.0), (549, 1.7, 1.7)):
            with self.subTest(cells=n, override=override):
                self.lsi.write_text("cell_id,LSI_1\n" + "".join(f"c{i},{i}\n" for i in range(n)),
                                    encoding="utf-8")
                out = self.root / str(n)
                fake = (np.zeros((n, 2)), [], [], [])
                with patch.object(cell_line, "train_cells", return_value=fake), \
                     patch.object(cell_line, "cluster_cells", return_value=np.zeros(n, dtype=int)) as cluster:
                    cell_line.run_cells(self.lsi, out, device="cpu", resolution=override)
                self.assertEqual(cluster.call_args.args[2], expected)
                metrics = json.loads((out / "cell_metrics.json").read_text())
                self.assertEqual(metrics["resolution"], expected)

    def test_cell_order_and_independence_from_labels(self):
        from pctsnet_preprocess.cell_line import run_cells

        first = run_cells(self.lsi, self.root / "first", device="cpu", epochs=2)
        with first.open(encoding="utf-8") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows[0], ["cell_id", "cluster"])
        self.assertEqual([row[0] for row in rows[1:]], self.ids)
        embeddings = first.parent / "cell_embeddings.csv"
        with embeddings.open(encoding="utf-8") as handle:
            vec = list(csv.reader(handle))
        self.assertEqual([row[0] for row in vec[1:]], self.ids)
        self.assertTrue(all(len(row) == 65 for row in vec))
        self.assertTrue(np.isfinite(np.asarray([r[1:] for r in vec[1:]], dtype=float)).all())
        self.assertNotIn("ARI", json.loads((first.parent / "cell_metrics.json").read_text()))

        # Supply labels in reverse order in R row-name format, deliberately
        # reusing predicted assignments to test name-based evaluation.
        meta = self.root / "metadata.tsv"
        meta.write_text("label\n" + "".join(f"{k}\t{v}\n" for k, v in rows[:0:-1]),
                        encoding="utf-8")
        other = run_cells(self.lsi, self.root / "other", device="cpu", epochs=2, metadata_path=meta)
        self.assertEqual(first.read_bytes(), other.read_bytes())
        self.assertEqual(embeddings.read_bytes(), (other.parent / embeddings.name).read_bytes())
        info = json.loads((other.parent / "cell_metrics.json").read_text())
        self.assertAlmostEqual(info["ARI"], 1.0)
        self.assertEqual(info["n_cells"], len(self.ids))
        self.assertEqual(info["neighbors"], 10)
        self.assertEqual(sum(info["cluster_sizes"]), len(self.ids))
        self.assertEqual(info["contrastive_reduction"], "ordered")
        self.assertEqual(len(info["lsi_values_sha256"]), 64)

    def test_contrastive_loss_and_gradient_match_source_order(self):
        import torch
        from pctsnet_preprocess.cell_model import ordered_contrast

        # Both forward rounding and gradient accumulation affect Louvain membership.
        rng = np.random.RandomState(4500)
        z = torch.tensor(rng.normal(size=(17, 8)), dtype=torch.float32, requires_grad=True)
        positive = [(i, j) for i in range(17) for j in range(i + 1, 17)]
        negative = [(j, i) for i, j in positive[::2]]
        reference = 0.0
        for i, j in positive:
            reference += torch.norm(z[i] - z[j], p=2).pow(2)
        for i, j in negative:
            reference += torch.relu(2.0 - torch.norm(z[i] - z[j], p=2)).pow(2)
        reference = reference / (len(positive) + len(negative) + 1e-6)
        value = ordered_contrast(z, positive, negative)
        self.assertTrue(torch.equal(value, reference))
        self.assertTrue(torch.equal(torch.autograd.grad(reference, z)[0],
                                    torch.autograd.grad(value, z)[0]))

    def test_truncated_or_invalid_cell_inputs(self):
        from pctsnet_preprocess.cell_line import run_cells

        meta = self.root / "metadata.tsv"
        meta.write_text("cell_id\tlabel\n001\tref\n", encoding="utf-8")
        out = self.root / "out"
        with self.assertRaisesRegex(ValueError, "No reference label"):
            run_cells(self.lsi, out, metadata_path=meta, device="cpu", epochs=1)
        for body, reason in (("C,1\nC,2\n", "duplicate"), ("C,nan\n", "finite"),
                             ("C,1\nD,1\n", "three cells")):
            self.lsi.write_text("cell_id,lsi\n" + body, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, reason):
                run_cells(self.lsi, out, device="cpu", epochs=1)
        self.assertFalse(out.exists())

    def test_tiny_complete_graph_has_no_test_nonedges(self):
        from pctsnet_preprocess.cell_model import sample_negatives, training_graph

        rng = np.random.RandomState(4500)
        graph, test, false = training_graph(self.data[:3], rng)
        self.assertEqual(len(test), 1)
        self.assertEqual(len(false), 0)
        labelled = graph.toarray() + np.eye(3)
        neg = sample_negatives(labelled, 7, rng)
        self.assertTrue(np.all(labelled[neg[:, 0], neg[:, 1]] == 0))
