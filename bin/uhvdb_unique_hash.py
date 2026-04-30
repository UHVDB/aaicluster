#!/usr/bin/env python

import argparse
import gzip
import sys

import polars as pl


def open_maybe_gzip(path: str, mode: str = "rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def parse_args(args=None):
    description = "Identify novel, unique sequences hashes."
    epilog = "Example usage: python uhvdb_unique_hash.py --help"

    parser = argparse.ArgumentParser(description=description, epilog=epilog)
    parser.add_argument(
        "-i",
        "--input_seqhash_tsv",
        help="Path to TSV file containing new sequence hashes.",
    )
    parser.add_argument(
        "-u",
        "--uhvdb_metadata_tsv",
        help="Path to existing UHVDB metadata TSV file."
    )
    parser.add_argument(
        "-o",
        "--output_combined_seqhash_tsv",
        help="Path to output combined TSV file.",
    )
    parser.add_argument(
        "-n",
        "--output_new_unique_fna",
        help="Path to output new, unique sequences in fasta format.",
    )
    parser.add_argument('--version', action='version', version='1.0.0')
    return parser.parse_args(args)


def main(args=None):
    args = parse_args(args)

    if args.uhvdb_metadata_tsv != '':
        # load UHVDB metadata (if provided)
        uhvdb_seqhash_df = pl.read_csv(args.uhvdb_metadata_tsv, separator='\t', columns=['original_id', 'hash'])

        uhvdb_hashes = set(
            uhvdb_seqhash_df["hash"]
        )
    else:
        uhvdb_hashes = set()
        uhvdb_seqhash_df = pl.DataFrame({
            "original_id": pl.Series([], dtype=pl.Utf8),
            "hash": pl.Series([], dtype=pl.Utf8),
        })

    # Load new hashes
    new_seqhash_df = pl.read_csv(args.input_seqhash_tsv, separator='\t', has_header=False, columns=['column_1', 'column_2']).rename({"column_1": "original_id", "column_2": "hash"})
    
    # write out combined tsv with original_id and hash for all sequences (including those already in UHVDB)
    combined_seqhash_df = pl.concat([uhvdb_seqhash_df, new_seqhash_df], how='vertical')
    combined_seqhash_df.write_csv(args.output_combined_seqhash_tsv, separator='\t')

    # identify new sequences to output based only on whether the hash is novel
    # relative to existing UHVDB hashes
    selected_ids = set(
        new_seqhash_df
            .filter(~pl.col('hash').is_in(uhvdb_hashes))
            .sort(['hash', 'original_id'])
            .unique(subset=['hash'], keep='first')
            ['original_id']
    )
    print(selected_ids)

    # write out selected sequences in fasta format
    with open_maybe_gzip(args.input_seqhash_tsv, 'rt') as in_tsv:
        with open(args.output_new_unique_fna, 'w') as out_fna:
            for line in in_tsv:
                original_id, hash, sequence = line.strip().split('\t')
                if original_id in selected_ids:
                    out_fna.write(f">{original_id}\n")
                    out_fna.write(f"{sequence}\n")

if __name__ == "__main__":
    sys.exit(main())
