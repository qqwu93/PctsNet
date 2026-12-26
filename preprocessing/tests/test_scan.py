from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from pctsnet_preprocess.mapping import read_mapping, read_vectors
from pctsnet_preprocess.scan import collect_hits, prepare_fasta, run_fimo, validate_meme


class ScanTests(TestCase):
    def setUp(self):
        d = TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.folder = Path(d.name)
        self.peaks = ["chr1:5-10", "chr1:1-20", "chr1:12-18", "chr2:5-10"]

    def write(self, name, content):
        f = self.folder / name
        # Make .fai offsets reproducible on both Windows and Unix.
        f.write_bytes(content.encode("utf-8"))
        return f

    def test_new_and_archived_vector_widths(self):
        ppi = self.write("ppi.txt", "protein1 protein2\nX Y\n")
        for dim in (16, 128):
            with self.subTest(dim=dim):
                row = " ".join(["1"] * dim)
                vec = self.write("tf.txt", f"2 {dim}\nX {row}\nY {row}\n")
                self.assertEqual(read_vectors(vec, ppi), ({"X": 1, "Y": 2}, 1, dim))

    def test_vector_width_must_match_header(self):
        ppi = self.write("ppi.txt", "protein1 protein2\nX Y\n")
        row = " ".join(["1"] * 128)
        vec = self.write("tf.txt", f"2 16\nX {row}\nY {row}\n")
        with self.assertRaisesRegex(ValueError, "Invalid TF vector"):
            read_vectors(vec, ppi)

    def test_homer_genomic_overlap_and_duplicate_hits(self):
        hits = self.write("hits.tsv", "motif_id\tsequence_name\tstart\tstop\n"
                          "H1\tchr1\t10\t10\nH1\tchr1\t10\t10\nH2\tchr1\t12\t13\n"
                          "H2\tchr2\t11\t15\n# archived FIMO\n")
        masks, info = collect_hits(hits, self.peaks, "homer", {"H1", "H2"})
        self.assertEqual(masks, [1, 3, 2, 0])
        self.assertEqual(info["hits_outside_filtered_peaks"], 1)
        self.assertEqual(info["fimo_hits"], 4)

    def test_direct_peak_mapping_does_not_transfer_hits(self):
        hits = self.write("hits.tsv", "motif_id\tsequence_name\tstart\tstop\n"
                          "M\tp1\t1\t3\nM\tchr1:12-18\t2\t5\n")
        masks, _ = collect_hits(hits, self.peaks, "jaspar", {"M"})
        self.assertEqual(masks, [1, 0, 1, 0])
        with self.assertRaises(ValueError):
            collect_hits(hits, self.peaks, "jaspar", {"other"})

    def test_sequence_extraction(self):
        genome = self.write("genome.fa", ">chr1\nACGTG\nTGCAC\n")
        self.write("genome.fa.fai", "chr1\t10\t6\t5\t6\n")
        target = self.folder / "test.fa"
        prepare_fasta(["chr1:2-9"], target, "jaspar", "bed", genome=genome)
        self.assertEqual(target.read_text(), ">p1\nGTGTGCA\n")
        prepare_fasta(["chr1:3-9"], target, "homer", "closed", genome=genome)
        self.assertEqual(target.read_text(), ">chr1:3-9\nGTGTGCA\n")
        with self.assertRaises(ValueError):
            prepare_fasta(["chr1:3-9"], self.folder / "wrong.fa", "jaspar", "bed", peak_fasta=target)
        genome.write_bytes(b">chr1\r\nACGTG\r\nTGCAC\r\n")
        self.write("genome.fa.fai", "chr1\t10\t7\t5\t7\n")
        prepare_fasta(["chr1:2-9"], target, "jaspar", "bed", genome=genome)
        self.assertEqual(target.read_text(), ">p1\nGTGTGCA\n")

    def test_names_alone_are_not_matrices(self):
        names = self.write("map.txt", "MOTIF M1 TF\nMOTIF M2 TF\n")
        with self.assertRaises(ValueError):
            validate_meme(names, read_mapping(names, None))
        tomtom = self.write("tomtom.tsv", "Query_ID\tTarget_ID\nH\tM1\nH\tM2\n# end\n")
        self.assertEqual(read_mapping(names, tomtom), {"H": {"TF"}})

    def test_fimo_argument_order(self):
        # Test launch arguments only. The separate 'fresh' demo needs the real MEME executable.
        folder = self.folder / "fimo_scan"
        folder.mkdir()
        self.write("fimo_scan/fimo.tsv", "# test\n")
        args = SimpleNamespace(out=self.folder, mode="jaspar", threshold=1e-4,
                               max_stored_scores=None, fimo="fimo", motifs="test.meme")
        with patch("pctsnet_preprocess.scan.subprocess.run") as launch:
            run_fimo(args, "peaks.fa")
            self.assertEqual(launch.call_args.args[0],
                             ["fimo", "--oc", str(folder), "--thresh", "0.0001", "test.meme", "peaks.fa"])
            args.mode = "homer"
            run_fimo(args, "peaks.fa")
            self.assertIn("--parse-genomic-coord", launch.call_args.args[0])
