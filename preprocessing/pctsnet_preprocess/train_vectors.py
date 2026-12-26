"""Train unweighted PPI embeddings and write a text-format Word2Vec file."""

import argparse
from pathlib import Path

import networkx as nx
from node2vec import Node2Vec


def read_ppi(path: Path) -> nx.Graph:
    """Preserve identifier case and the input order of the two endpoints."""
    graph = nx.Graph()
    with path.open(encoding="utf-8-sig") as stream:
        if stream.readline().split() != ["protein1", "protein2"]:
            raise ValueError(f"{path}: expected header 'protein1 protein2'")
        for number, line in enumerate(stream, start=2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2:
                raise ValueError(f"{path}:{number}: expected two protein identifiers")
            # An undirected Graph collapses repeated and reversed edges.
            graph.add_edge(fields[0], fields[1])
    if not graph.number_of_edges():
        raise ValueError(f"{path}: no protein interactions found")
    return graph


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ppi_file", type=Path)
    parser.add_argument("output_word2vec_txt", type=Path)
    parser.add_argument("seed", type=int)
    parser.add_argument("workers", type=int, help="Use 1 for reproducible training.")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be a positive integer")
    if not 0 <= args.seed < 2**32:
        parser.error("seed must be between 0 and 4294967295")
    if args.ppi_file.resolve() == args.output_word2vec_txt.resolve():
        parser.error("the output file must differ from the input PPI file")

    try:
        graph = read_ppi(args.ppi_file)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    # Seed both the random walks and the skip-gram optimizer.
    walks = Node2Vec(
        graph, dimensions=16, walk_length=80, num_walks=10,
        p=1, q=1, workers=args.workers, seed=args.seed, quiet=True,
    )
    vectors = walks.fit(
        window=5, sg=1, epochs=5, min_count=1,
        workers=args.workers, seed=args.seed,
    ).wv
    if set(vectors.index_to_key) != set(graph):
        raise RuntimeError("The trained vocabulary does not match the PPI graph.")
    args.output_word2vec_txt.parent.mkdir(parents=True, exist_ok=True)
    vectors.save_word2vec_format(str(args.output_word2vec_txt), binary=False)
    print(
        f"Node2Vec: {len(graph)} proteins, {graph.number_of_edges()} edges, "
        f"{vectors.vector_size} dimensions, seed={args.seed}, workers={args.workers}"
    )


if __name__ == "__main__":
    main()
