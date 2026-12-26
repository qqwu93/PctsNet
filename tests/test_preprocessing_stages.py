"""File handoffs in the staged workflow, without running external motif tools."""
from argparse import Namespace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from pctsnet_preprocess.homer_to_meme import main as convert
from pctsnet_preprocess.mapping import write_links
from pctsnet_preprocess.stages import load_hits, read_bed, resolve_inputs


class StageTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        for name in ("fimo_scan", "tomtom_result", "homer_result"):
            (self.work / name).mkdir()
        self.write("peak.bed", "chr1\t10\t20\nchr1\t40\t50\n")
        self.write("peak_seq.txt", ">chr1:10-20\nACGTAGACTG\n>chr1:40-50\nAACTTTTTTA\n")
        self.write("homer_result/homerMotifs.all.motifs",
                   ">A\n1 0 0 0\n>C\n0 1 0 0\n")
        self.write("jaspar.meme", "MEME version 5\nMOTIF M1 TF_A\nMOTIF M2 TF_B\n")
        self.write("fimo_scan/fimo.tsv", "motif_id\tsequence_name\tstart\tstop\n"
                   "1-A\tchr1\t12\t12\n1-A\tchr1\t16\t16\n2-C\tchr1\t42\t42\n")
        self.write("tomtom_result/tomtom.tsv", "Query_ID\tTarget_ID\n"
                   "1-A\tM1\n1-A\tM2\n1-A\tM1\n")
        self.args = Namespace(work_dir=self.work, filtered_counts=None, metadata=None,
                              bed=None, fimo_tsv=None, tomtom=None, motifs=None,
                              jaspar=self.work / "jaspar.meme", matched_only=False)

    def write(self, name, contents):
        (self.work / name).write_text(contents, encoding="ascii")

    def test_default_paths_and_distinct_tf_links(self):
        convert(["--work-dir", str(self.work)])
        a = resolve_inputs(self.args)
        self.assertEqual(a.filtered_counts, self.work / "count_matrix_filter.RDS")
        self.assertEqual(a.motifs, self.work / "homerMotifs.all.meme")
        self.assertIsNone(a.metadata)
        peaks = read_bed(a.bed)
        mapping, ids, masks, stats = load_hits(a, peaks)
        self.assertEqual(mapping["1-A"], {"TF_A", "TF_B"})
        self.assertEqual(stats["motif_peaks"], 2)
        write_links(self.work, peaks, masks, mapping, ids, {"TF_A": 2, "TF_B": 1},
                    save_links=False)
        rows = (self.work / "embedding_indices.tsv").read_text().splitlines()
        self.assertEqual(rows[1:], ["1\t1,2", "2\t0"])
        self.assertFalse((self.work / "motif_to_TF.tsv").exists())
        self.assertFalse((self.work / "peak_TF.tsv.gz").exists())

    def test_reuse_hits_without_meme_and_filter_unmatched_motifs(self):
        self.args.matched_only = True
        a = resolve_inputs(self.args)
        self.assertIsNone(a.motifs)
        _, _, masks, stats = load_hits(a, read_bed(a.bed))
        self.assertEqual(masks, [1, 0])
        self.assertEqual(stats["motif_peaks"], 1)
        self.assertEqual(stats["peaks_with_fimo_hits"], 2)

    def test_override_and_optional_metadata(self):
        self.write("metadata_filter.tsv", "label\ncell1\tA\n")
        self.args.bed = self.work / "other.bed"
        a = resolve_inputs(self.args)
        self.assertEqual(a.bed, self.work / "other.bed")
        self.assertEqual(a.metadata, self.work / "metadata_filter.tsv")
