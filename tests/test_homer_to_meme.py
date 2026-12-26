from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from pctsnet_preprocess.homer_to_meme import convert, main


class HomerConversionTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.homer = Path(tmp.name) / "input.motifs"
        self.fasta = Path(tmp.name) / "peaks.fa"
        self.out = Path(tmp.name) / "output.meme"
        self.fasta.write_text(">p1\naa\nCN\n>p2\nGt\n", encoding="ascii")

    def test_global_numbering_and_original_precision(self):
        row = "0.509 0.100 0.230 0.160\n"
        # The second length group starts again at rank 1. A consensus may recur.
        self.homer.write_text(
            ">AC\t1-AC\n" + row * 2 + ">ACT\t1-ACT\n" + row * 3
            + ">AC\t1-AC\n" + row * 2, encoding="ascii")
        main(["--homer", str(self.homer), "--fasta", str(self.fasta), "--out", str(self.out)])
        text = self.out.read_text(encoding="ascii")
        self.assertEqual([s for s in text.splitlines() if s.startswith("MOTIF ")],
                         ["MOTIF 1-AC", "MOTIF 2-ACT", "MOTIF 3-AC"])
        self.assertIn("A 0.4000000 C 0.2000000 G 0.2000000 T 0.2000000", text)
        self.assertIn("w= 3 nsites= 20 E= 0", text)
        self.assertEqual(text.count("0.509\t0.100\t0.230\t0.160"), 7)
        with self.assertRaises(FileExistsError):
            convert(self.homer, self.fasta, self.out)
        self.assertEqual(self.out.read_text(encoding="ascii"), text)

    def test_malformed_motifs_never_create_output(self):
        for data in ("", "0 1 0 0\n", ">A\n0 0 0\n", ">A\n0 0 0 0\n",
                     ">A\nnan 1 0 0\n", ">AC\n1 0 0 0\n", ">A\n-1 1 1 0\n"):
            with self.subTest(data=data):
                self.homer.write_text(data, encoding="ascii")
                with self.assertRaises(ValueError):
                    convert(self.homer, self.fasta, self.out)
                self.assertFalse(self.out.exists())

    def test_no_background_bases(self):
        self.homer.write_text(">A\n1 0 0 0\n", encoding="ascii")
        self.fasta.write_text(">p1\nNN\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "no A, C, G or T"):
            convert(self.homer, self.fasta, self.out)
        self.assertFalse(self.out.exists())
