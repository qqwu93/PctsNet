"""Check CLI file handoffs without loading R, Signac or the model stack."""
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from pctsnet_preprocess.pipeline import lsi_main


class LsiCommandTests(TestCase):
    @patch("pctsnet_preprocess.pipeline.subprocess.run")
    def test_reads_both_preprocessing_outputs(self, run):
        root = Path("results train")
        out = Path("stages") / "lsi"
        lsi_main(["--data-dir", str(root), "--out", str(out)])
        run.assert_called_once()
        cmd = run.call_args.args[0]
        self.assertEqual(Path(cmd[2]).name, "signac_to_python.R")
        self.assertEqual(cmd[cmd.index("--counts") + 1], str(root / "count_matrix_filter2.RDS"))
        self.assertEqual(cmd[cmd.index("--metadata") + 1], str(root / "metadata_filter.tsv"))
        self.assertEqual(cmd[cmd.index("--out") + 1], str(out))

    @patch("pctsnet_preprocess.pipeline.subprocess.run")
    def test_individual_paths_still_supported(self, run):
        lsi_main(["--counts", "a.RDS", "--metadata", "b.tsv", "--out", "lsi"])
        cmd = run.call_args.args[0]
        self.assertEqual(cmd[cmd.index("--counts") + 1], "a.RDS")
        self.assertEqual(cmd[cmd.index("--metadata") + 1], "b.tsv")
