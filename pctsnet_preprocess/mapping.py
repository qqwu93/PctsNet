"""Build interpretable peak/TF links and distinct TF indices for the R aggregation."""
from collections import defaultdict
from contextlib import nullcontext
import csv
import gzip
import math
from .scan import open_text


def read_mapping(names_path, tomtom_path, *, jaspar_meme=False):
    names = {}
    with open_text(names_path) as f:
        for line in f:
            fields = line.split()
            if not fields or line.lstrip().startswith("#"):
                continue
            if jaspar_meme and fields[0] != "MOTIF":
                continue
            if len(fields) != 3 or fields[0] != "MOTIF":
                raise ValueError("Expected 'MOTIF <ID> <TF>' annotations. "
                                 "Use --motif-tf if the target MEME file lacks TF names.")
            _, ident, tf = fields
            if ident in names and names[ident] != tf:
                raise ValueError(f"Conflicting names for {ident}")
            if "|" in tf or "|" in ident:
                raise ValueError("The character | is reserved for list columns")
            names[ident] = tf
    if not names:
        raise ValueError("No motif-to-TF names")
    if not tomtom_path:
        return {k: {v} for k, v in names.items()}
    result = defaultdict(set)
    with open_text(tomtom_path) as f:
        rows = csv.DictReader((l for l in f if l.strip() and not l.startswith("#")), delimiter="\t")
        for row in rows:
            target, query = row["Target_ID"], row["Query_ID"]
            if target not in names:
                raise ValueError(f"Unmapped Tomtom target {target}")
            result[query].add(names[target])
    if not result:
        raise ValueError("Empty Tomtom mapping")
    return dict(result)


def read_vectors(path, ppi):
    with open_text(ppi) as f:
        lines = (line.split() for line in f if line.strip())
        if next(lines, []) != ["protein1", "protein2"]:
            raise ValueError("PPI header must be protein1 protein2")
        edges = set()
        for row in lines:
            if len(row) != 2:
                raise ValueError("PPI file needs exactly two columns")
            edges.add(tuple(sorted(row)))
        proteins = {p for edge in edges for p in edge}
    with open_text(path) as f:
        shape = next(f, "").split()
        if len(shape) != 2 or int(shape[1]) not in (16, 128):
            raise ValueError("Expected 16-dimensional vectors or a legacy 128-dimensional archive")
        dimensions = int(shape[1])
        order = {}
        for i, line in enumerate(f, 1):
            parts = line.split()
            if len(parts) != dimensions + 1 or not all(math.isfinite(float(s)) for s in parts[1:]):
                raise ValueError(f"Invalid TF vector at row {i}")
            if parts[0] in order:
                raise ValueError(f"Repeated TF {parts[0]}")
            order[parts[0]] = i
    if len(order) != int(shape[0]) or not order or set(order) != proteins:
        raise ValueError("Vector names must match all unique protein IDs in the supplied PPI")
    return order, len(edges), dimensions


def decode_motifs(mask, motif_names):
    while mask:
        low_bit = mask & -mask
        yield motif_names[low_bit.bit_length()-1]
        mask -= low_bit


def write_links(out, peaks, masks, mapping, ids, order, *, save_links=True):
    names = sorted(ids)
    if save_links:
        with (out / "motif_to_TF.tsv").open("w", encoding="utf-8", newline="\n") as f:
            f.write("motif_id\tTF\tin_PPI\n")
            for motif in names:
                for tf in sorted(mapping[motif]):
                    f.write(f"{motif}\t{tf}\t{int(tf in order)}\n")
    if not any(mapping[m].intersection(order) for m in names):
        raise ValueError("No TF name matches PPI proteins. Check species and exact ID case.")
    all_pairs = used_pairs = zero = 0
    observed = set()
    # A compact row per peak avoids materialising tens of millions of repeated peak strings.
    links = (gzip.GzipFile(filename=str(out / "peak_TF.tsv.gz"), mode="wb",
                           compresslevel=2, mtime=0) if save_links else nullcontext())
    with links as table, (out / "embedding_indices.tsv").open("w", encoding="utf-8", newline="\n") as idx:
        if table is not None:
            table.write(b"peak\tmotif_ids\tTFs\tTFs_in_PPI\n")
        idx.write("peak_index\ttf_indices\n")
        for i, mask in enumerate(masks):
            if not mask:
                continue
            motifs = list(decode_motifs(mask, names))
            observed.update(motifs)
            tfs = sorted(set().union(*(mapping[m] for m in motifs)))
            embedded = [t for t in tfs if t in order]
            all_pairs += len(tfs)
            used_pairs += len(embedded)
            zero += int(not embedded)
            if table is not None:
                table.write(("\t".join((peaks[i], "|".join(motifs), "|".join(tfs),
                                        "|".join(embedded))) + "\n").encode("utf-8"))
            positions = sorted(order[t] for t in embedded)
            idx.write(f"{i+1}\t{','.join(map(str, positions)) or '0'}\n")
    if used_pairs == 0:
        raise ValueError("All observed TFs are missing from the PPI. Check identifiers.")
    return {"observed_motifs": len(observed), "candidate_peak_tf_pairs": all_pairs,
            "embedded_peak_tf_pairs": used_pairs, "zero_tf_peaks": zero}
