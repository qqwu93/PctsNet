"""Prepare peak sequences, run MEME Suite FIMO, or read archived FIMO hits."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import gzip
import re
from pathlib import Path
import subprocess


def open_text(path):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8-sig")


def parse_peak(name):
    match = re.fullmatch(r"(.+):(\d+)-(\d+)", name)
    if not match:
        raise ValueError(f"Expected chr:start-end, got {name!r}")
    chrom, left, right = match.groups()
    return chrom, int(left), int(right)


def read_fasta(path):
    name = None
    seq = []
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].strip().split()[0]
                seq = []
            elif line.strip():
                if name is None:
                    raise ValueError("Missing FASTA header")
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def genome_records(path, peaks, closed):
    """Read slices by standard .fai offsets without loading the entire genome."""
    if str(path).lower().endswith(".gz"):
        raise ValueError("Supply a plain genome FASTA with .fai, or use --peak-fasta")
    with open(str(path) + ".fai", encoding="utf-8") as f:
        index = {row[0]: tuple(map(int, row[1:5])) for row in
                 (line.rstrip().split("\t") for line in f if line.strip())}
    with open(path, "rb") as f:
        for peak in peaks:
            chrom, start, end = parse_peak(peak)
            start -= int(closed)
            if chrom not in index:
                raise ValueError(f"Chromosome {chrom!r} absent from FASTA index")
            size, offset, bases, width = index[chrom]
            if not 0 <= start < end <= size or bases <= 0 or width < bases:
                raise ValueError(f"Invalid FASTA interval or .fai entry for {peak}")
            first = offset + (start // bases) * width + start % bases
            last = offset + ((end-1) // bases) * width + (end-1) % bases
            f.seek(first)
            seq = f.read(last - first + 1).replace(b"\n", b"").replace(b"\r", b"")
            yield peak, seq.decode("ascii")


def prepare_fasta(peaks, target, mode, coords, peak_fasta=None, genome=None):
    closed = coords == "closed"
    if peak_fasta:
        needed = set(peaks)
        seqs = {}
        for name, seq in read_fasta(peak_fasta):
            if name in needed:
                if name in seqs:
                    raise ValueError(f"Duplicate FASTA peak {name}")
                seqs[name] = seq
        if len(seqs) != len(peaks):
            missing = next(p for p in peaks if p not in seqs)
            raise ValueError(f"Peak FASTA lacks {len(peaks)-len(seqs)} peaks, e.g. {missing}")
        records = ((peak, seqs[peak]) for peak in peaks)
    else:
        records = genome_records(genome, peaks, closed)

    with open(target, "w", newline="\n", encoding="ascii") as out:
        for i, (peak, seq) in enumerate(records, 1):
            _, start, end = parse_peak(peak)
            if len(seq) != end - start + int(closed) or not seq or (closed and start < 1):
                raise ValueError(f"FASTA length mismatch for {peak}. Check --coordinates")
            if not re.fullmatch("[ACGTNRYSWKMBDHV]+", seq, flags=re.I):
                raise ValueError(f"Unexpected FASTA characters in {peak}")
            # Direct scans use unique IDs so hits never leak into a neighbouring peak.
            # Historical scans used genomic coordinates and interval overlap.
            name = peak if mode == "homer" else f"p{i}"
            out.write(f">{name}\n{seq}\n")


def validate_meme(path, mapping=None):
    ids = []
    matrices = 0
    with open_text(path) as f:
        for line in f:
            fields = line.split()
            if fields and fields[0] == "MOTIF":
                if len(fields) < 2:
                    raise ValueError("Empty MOTIF declaration")
                ids.append(fields[1])
            if line.strip().startswith("letter-probability matrix:"):
                matrices += 1
    if not ids or len(ids) != matrices or len(set(ids)) != len(ids):
        raise ValueError("Use a MEME motif file with a probability matrix for each ID. "
                         "motif_TF.txt alone is a name map.")
    unknown = set(ids).difference(mapping) if mapping is not None else set()
    if unknown:
        raise ValueError(f"{len(unknown)} motif IDs lack TF mappings, e.g. {sorted(unknown)[:4]}. "
                         "Check motif release or supply the corresponding --tomtom for HOMER.")
    return set(ids)


def run_fimo(args, fasta):
    directory = args.out / "fimo_scan"
    cmd = [args.fimo, "--oc", str(directory)]
    if args.mode == "homer":
        cmd.append("--parse-genomic-coord")
    if args.threshold is not None:
        cmd.extend(["--thresh", str(args.threshold)])
    if args.max_stored_scores is not None:
        cmd.extend(["--max-stored-scores", str(args.max_stored_scores)])
    cmd.extend([str(args.motifs), str(fasta)])
    with (args.out / "fimo.log").open("w", encoding="utf-8") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    hits = directory / "fimo.tsv"
    if not hits.is_file():
        raise ValueError("FIMO did not produce fimo_scan/fimo.tsv. Check fimo.log.")
    return hits


def interval_index(peaks):
    # Closed endpoints reproduce the original GRanges + findOverlaps calculation.
    grouped = defaultdict(list)
    for i, peak in enumerate(peaks):
        chrom, start, end = parse_peak(peak)
        grouped[chrom].append((start, end, i))
    result = {}
    for chrom, items in grouped.items():
        items.sort()
        starts, ends, indices = zip(*items)
        maxima = []
        high = -1
        for end in ends:
            high = max(high, end)
            maxima.append(high)
        result[chrom] = (starts, ends, indices, maxima)
    return result


def collect_hits(path, peaks, mode, motif_ids):
    """One bit per motif per peak. Repeated FIMO hits do not change TF weights."""
    peak_ids = {peak: i for i, peak in enumerate(peaks)}
    intervals = interval_index(peaks) if mode == "homer" else {}
    bits = {name: 1 << k for k, name in enumerate(sorted(motif_ids))}
    masks = [0] * len(peaks)
    n = 0
    outside = 0
    header = None
    with open_text(path) as f:
        for line_no, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue
            if header is None:
                header = line.strip().split("\t")
                ii, si, ai, bi = [header.index(k) for k in
                                  ("motif_id", "sequence_name", "start", "stop")]
                last = max(ii, si, ai, bi)
                continue
            row = line.rstrip("\r\n").split("\t", last + 1)
            if len(row) <= last:
                raise ValueError(f"Truncated FIMO record at line {line_no}")
            motif, seq = row[ii], row[si]
            a, b = int(row[ai]), int(row[bi])
            if b < a or a < 0:
                raise ValueError(f"Invalid FIMO interval at line {line_no}")
            if motif not in bits:
                raise ValueError(f"Unknown FIMO motif {motif!r} at line {line_no}. Check mode and motif IDs.")
            bit = bits[motif]
            n += 1
            if seq in peak_ids:
                masks[peak_ids[seq]] |= bit
            elif mode == "jaspar" and seq.startswith("p") and seq[1:].isdigit():
                j = int(seq[1:]) - 1
                if not 0 <= j < len(peaks):
                    raise ValueError(f"Invalid FIMO record ID {seq}")
                masks[j] |= bit
            elif seq in intervals:
                starts, ends, indices, maxima = intervals[seq]
                seen = False
                for j in range(bisect_left(maxima, a), bisect_right(starts, b)):
                    if ends[j] >= a:
                        masks[indices[j]] |= bit
                        seen = True
                outside += int(not seen)
            else:
                raise ValueError(f"Unexpected FIMO sequence {seq!r}. Direct mode needs peak IDs or p1, p2, ... "
                                 "in peak_filter.txt order. For historical genomic hits use --mode homer.")
    if header is None or not any(masks):
        raise ValueError("No overlapping FIMO hits. Check peak IDs, genome build and coordinates.")
    return masks, {"fimo_hits": n, "hits_outside_filtered_peaks": outside,
                   "motif_peaks": sum(bool(x) for x in masks)}
