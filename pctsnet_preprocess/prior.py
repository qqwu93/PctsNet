"""Export the Tomtom TF list, then build the STRING prior before Node2Vec."""
import argparse
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
LINKS = "9606.protein.links.detailed.v12.0.txt"
ARCHIVE_SHA256 = "fbed2b7fee5a140dacf4c4e2a034730c6e58f3bf844c958a53ddd2dfedefe76d"


def _parser(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--work-dir", type=Path, default=Path("."),
                        help="Preprocessing directory (default: current directory)")
    parser.add_argument("--out", type=Path, help="Override the output file path")
    parser.add_argument("--rscript", default="Rscript", help="Path to Rscript")
    return parser


def _run(parser, rscript, script, inputs, output):
    for path in inputs:
        if not path.is_file():
            parser.error(f"Missing input: {path}")
    if output.exists():
        parser.error(f"Output already exists: {output}. Choose another --out path.")
    try:
        output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([rscript, "--vanilla", str(HERE / script),
                        *map(str, inputs), str(output)], check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{script} failed: {exc}\n")


def motif_main(argv=None):
    parser = _parser("Save the TFs matched to each Tomtom query as motif_TF_predict.RDS.")
    parser.add_argument("--jaspar", type=Path, required=True, help="Tomtom target MEME database")
    parser.add_argument("--tomtom", type=Path, help="Override tomtom_result/tomtom.tsv")
    args = parser.parse_args(argv)
    tomtom = args.tomtom or args.work_dir / "tomtom_result" / "tomtom.tsv"
    output = args.out or args.work_dir / "motif_TF_predict.RDS"
    _run(parser, args.rscript, "motif_TF_predict.R", [tomtom, args.jaspar], output)


def ppi_main(argv=None):
    parser = _parser("Filter experimental STRING interactions to TFs in motif_TF_predict.RDS.")
    parser.add_argument("--string-dir", type=Path, required=True,
                        help="Directory with the human STRING v12.0 links and the two name lookups")
    parser.add_argument("--links", type=Path, help="Override the STRING links table (.txt, .gz or .xz)")
    parser.add_argument("--motif-rds", type=Path, help="Override the input motif_TF_predict.RDS")
    args = parser.parse_args(argv)
    root = args.string_dir
    names = [root / "protein_name1.RDS", root / "protein_name2.RDS"]
    motif = args.motif_rds or args.work_dir / "motif_TF_predict.RDS"
    output = args.out or args.work_dir / "protein_protein.txt"
    links = args.links
    if links is None:
        links = next((root / (LINKS + suffix) for suffix in (".xz", "", ".gz")
                      if (root / (LINKS + suffix)).is_file()), None)
    if links is not None:
        _run(parser, args.rscript, "stringdata_filter.R", [links, *names, motif], output)
        return

    # The repository stores one lossless XZ stream in three Git-sized pieces.
    # Join only the compressed bytes. R reads the table a block at a time.
    parts = [root / f"{LINKS}.xz.{i:03d}" for i in range(1, 4)]
    for part in parts:
        if not part.is_file():
            parser.error(f"Missing {part}. Supply all three parts or use --links FILE.")
    with TemporaryDirectory(prefix="pctsnet-string-") as tmp:
        links = Path(tmp) / (LINKS + ".xz")
        digest = hashlib.sha256()
        with links.open("xb") as target:
            for part in parts:
                with part.open("rb") as source:
                    while block := source.read(1024 * 1024):
                        digest.update(block)
                        target.write(block)
        if digest.hexdigest() != ARCHIVE_SHA256:
            parser.error("STRING archive checksum mismatch. Check all three parts in --string-dir.")
        _run(parser, args.rscript, "stringdata_filter.R", [links, *names, motif], output)
