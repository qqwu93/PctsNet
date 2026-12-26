import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from pctsnet_preprocess.cli import node2vec_main


class Node2VecCliTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(tmp.name)
        Path("protein_protein.txt").write_text("protein1\tprotein2\nA\tB\n", encoding="utf-8")

    @patch("pctsnet_preprocess.cli.train_node2vec")
    def test_default_filenames_and_training_settings(self, train):
        with patch.object(sys, "argv", ["pctsnet-node2vec"]):
            node2vec_main()
        train.assert_called_once_with(Path("protein_protein.txt"), Path("node2vec_embeddings.txt"),
                                      4500, 1)

    @patch("pctsnet_preprocess.cli.train_node2vec")
    def test_output_is_never_overwritten(self, train):
        existing = Path("node2vec_embeddings.txt")
        existing.write_text("keep", encoding="utf-8")
        with patch.object(sys, "argv", ["pctsnet-node2vec"]), patch("sys.stderr"):
            with self.assertRaises(SystemExit) as exc:
                node2vec_main()
        self.assertEqual(exc.exception.code, 2)
        self.assertEqual(existing.read_text(encoding="utf-8"), "keep")
        train.assert_not_called()
