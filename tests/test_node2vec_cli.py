import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from pctsnet_preprocess.cli import node2vec_main, node2vec_versions, train_node2vec


class Node2VecCliTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(tmp.name)
        Path("protein_protein.txt").write_text("protein1\tprotein2\nA\tB\n", encoding="utf-8")

    @patch.dict(os.environ, {"PCTSNET_NODE2VEC_PYTHON": "/test dir/bin/python",
                             "PYTHONPATH": "/main", "PYTHONHOME": "/main"})
    @patch("pctsnet_preprocess.cli.subprocess.run")
    def test_worker_and_version_check_use_the_same_interpreter(self, run):
        run.return_value.stdout = '{"python":"3.12.13","node2vec":"0.5.0","numpy":"1.26.4"}'
        self.assertEqual(node2vec_versions()["numpy"], "1.26.4")
        train_node2vec(Path("ppi.txt"), Path("vectors.txt"), 4500, 1)
        check, train = run.call_args_list
        for call in (check, train):
            self.assertEqual(call.args[0][0], "/test dir/bin/python")
            self.assertNotIn("PYTHONPATH", call.kwargs["env"])
            self.assertNotIn("PYTHONHOME", call.kwargs["env"])
        self.assertEqual(check.args[0][-1], "--check")
        self.assertEqual(train.kwargs["env"]["PYTHONHASHSEED"], "4500")
        self.assertEqual(train.args[0][-4:], ["ppi.txt", "vectors.txt", "4500", "1"])

    @patch.dict(os.environ, {"PCTSNET_NODE2VEC_PYTHON": ""})
    @patch("pctsnet_preprocess.cli.sys.version_info", (3, 13, 5))
    def test_missing_worker_configuration_is_actionable(self):
        with self.assertRaisesRegex(ValueError, "PCTSNET_NODE2VEC_PYTHON"):
            node2vec_versions()

    @patch("pctsnet_preprocess.cli.node2vec_versions", return_value={"node2vec": "0.5.0"})
    @patch("pctsnet_preprocess.cli.train_node2vec")
    def test_check_needs_no_ppi_and_skips_training(self, train, versions):
        with patch.object(sys, "argv", ["pctsnet-node2vec", "--check"]), patch("sys.stdout"):
            node2vec_main()
        versions.assert_called_once_with()
        train.assert_not_called()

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
