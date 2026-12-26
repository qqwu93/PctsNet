"""Convert HOMER discovery matrices to one MEME file for FIMO and Tomtom."""

import argparse
import math
from pathlib import Path
import re

from .scan import open_text, read_fasta


def _matrices(path):
    motifs = []
    with open_text(path) as stream:
        for line_no, line in enumerate(stream, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                consensus = line.split()[0][1:]
                if not re.fullmatch("[ACGTRYSWKMBDHVN]+", consensus, re.I):
                    raise ValueError(f"{path}:{line_no}: invalid DNA consensus")
                # HOMER can restart the rank in column two for each motif length.
                motifs.append((consensus, []))
                continue
            fields = line.split()
            if not motifs or len(fields) != 4:
                raise ValueError(f"{path}:{line_no}: expected a HOMER header then A C G T rows")
            try:
                values = [float(field) for field in fields]
            except ValueError as exc:
                raise ValueError(f"{path}:{line_no}: nonnumeric probability") from exc
            # Four probabilities rounded to three decimals can deviate by 0.002.
            if (not all(0 <= x <= 1 for x in values)
                    or not math.isclose(sum(values), 1.0, abs_tol=0.002000001)):
                raise ValueError(f"{path}:{line_no}: invalid probability row")
            # Preserve the original probability strings, including trailing zeroes.
            motifs[-1][1].append("\t".join(fields))
    if not motifs:
        raise ValueError(f"{path}: no HOMER motifs")
    for consensus, rows in motifs:
        if len(rows) != len(consensus):
            raise ValueError(f"{path}: matrix width does not match consensus {consensus}")
    return motifs


def _background(path):
    counts = dict.fromkeys("ACGT", 0)
    for name, sequence in read_fasta(path):
        sequence = sequence.upper()
        if not re.fullmatch("[ACGTRYSWKMBDHVN]+", sequence):
            raise ValueError(f"{path}: invalid or empty DNA sequence for {name}")
        for base in counts:
            counts[base] += sequence.count(base)
    total = sum(counts.values())
    if not total:
        raise ValueError(f"{path}: no A, C, G or T bases in peak FASTA")
    return " ".join(f"{base} {count / total:.7f}" for base, count in counts.items())


def convert(homer: Path, fasta: Path, out: Path):
    if out.exists():
        raise FileExistsError(f"Choose a new output path: {out}")
    motifs = _matrices(homer)
    background = _background(fasta)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="ascii", newline="\n") as stream:
        stream.write("MEME version 5.5.0\n\nALPHABET = ACGT\n\nstrands: + -\n\n")
        stream.write(f"Background letter frequencies\n{background}\n")
        for number, (consensus, rows) in enumerate(motifs, 1):
            stream.write(f"\nMOTIF {number}-{consensus}\n")
            stream.write(f"letter-probability matrix: alength= 4 w= {len(rows)} nsites= 20 E= 0\n")
            stream.write("\n".join(rows) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, help="Directory with peak_seq.txt and homer_result/")
    parser.add_argument("--homer", type=Path, help="HOMER homerMotifs.all.motifs")
    parser.add_argument("--fasta", type=Path, help="Peak FASTA for background frequencies")
    parser.add_argument("--out", type=Path, help="New MEME motif file")
    args = parser.parse_args(argv)
    if args.work_dir is not None:
        args.homer = args.homer or args.work_dir / "homer_result" / "homerMotifs.all.motifs"
        args.fasta = args.fasta or args.work_dir / "peak_seq.txt"
        args.out = args.out or args.work_dir / "homerMotifs.all.meme"
    if not all((args.homer, args.fasta, args.out)):
        parser.error("Provide --work-dir or all of --homer, --fasta and --out")
    try:
        convert(args.homer, args.fasta, args.out)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
