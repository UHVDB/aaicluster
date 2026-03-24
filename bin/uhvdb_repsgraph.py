#!/usr/bin/env python

import argparse
import gzip
import sys

import polars as pl


def open_maybe_gzip(path: str, mode: str = "rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)

def write_empty_output(path: str):
    with open_maybe_gzip(path, "wt"):
        pass


def parse_args(args=None):
    parser = argparse.ArgumentParser(
        description="Filter a gANI graph to retain only edges where both IDs exist in the ID list."
    )
    parser.add_argument(
        "--input_ids",
        required=True,
        help="Path to single-column ID file (.txt or .txt.gz).",
    )
    parser.add_argument(
        "--input_graph",
        required=True,
        help="Path to graph file with columns: id1, id2, gani (.tsv or .tsv.gz).",
    )
    parser.add_argument(
        "--output_graph",
        required=True,
        help="Path to filtered output graph (.tsv or .tsv.gz).",
    )
    parser.add_argument("--version", action="version", version="1.0.0")
    return parser.parse_args(args)


def main(args=None):
    args = parse_args(args)

    # load IDs
    ids_df = set(
        pl.read_csv(
            args.input_ids,
            separator="\t",
            has_header=False,
            new_columns=["id"],
        )
        ['id']
    )

    # load graph (handle empty input file)
    try:
        graph_df = pl.read_csv(
            args.input_graph,
            separator="\t",
            has_header=False,
            new_columns=["id1", "id2", "gani"],
        )
    except pl.exceptions.NoDataError:
        write_empty_output(args.output_graph)
        return 0

    if graph_df.height == 0:
        write_empty_output(args.output_graph)
        return 0

    # filter to graph to only include edges where both id1 and id2 are in ids_df
    (
        graph_df
            .filter(
                (pl.col("id1").is_in(ids_df)) &
                (pl.col("id2").is_in(ids_df))
            )
            .filter(pl.col("gani").is_not_null())
            .select(["id1", "id2", "gani"])
            .write_csv(args.output_graph, separator="\t", include_header=False)
    )


if __name__ == "__main__":
    sys.exit(main())
