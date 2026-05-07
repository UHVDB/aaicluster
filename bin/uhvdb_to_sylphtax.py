#!/usr/bin/env python

import argparse
import sys

import polars as pl


def parse_args(args=None):
    description = "Build Sylph-style taxonomy metadata from UHVDB metadata TSV."
    epilog = "Example usage: python uhvdb_to_sylphtax.py --help"

    parser = argparse.ArgumentParser(description=description, epilog=epilog)
    parser.add_argument(
        "-m",
        "--metadata",
        help="Path to UHVDB metadata TSV (e.g. uhvdb_v5_final_metadata.tsv.gz).",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output TSV for Sylph (species_rep, final_virus_taxonomy, host_lineage; no header).",
    )
    parser.add_argument("--version", action="version", version="1.0.0")
    return parser.parse_args(args)


def main(args=None):
    args = parse_args(args)

    uhvdb_metadata = pl.read_csv(args.metadata, separator="\t")

    uhvdb_metadata_tax = (
        uhvdb_metadata.with_columns([
            (
                pl.col("genomad_taxonomy").str.replace(r"viricetes;.*", "viricetes;;")
                    + pl.lit("vFAM-")
                    + pl.col("family_cluster_id").cast(pl.String)
                    + pl.lit(";vSUBFAM-")
                    + pl.col("subfamily_cluster_id").cast(pl.String)
                    + pl.lit(";vGENUS-")
                    + pl.col("genus_cluster_id").cast(pl.String)
                    + pl.lit(";vSUBGENUS-")
                    + pl.col("subgenus_cluster_id").cast(pl.String)
                    + pl.lit(";vSPECIES-")
                    + pl.col("species_cluster_id").cast(pl.String)
            ).alias("final_virus_taxonomy"),
        ])
    )

    if "host_lineage" in uhvdb_metadata_tax.columns:
        uhvdb_metadata_tax = uhvdb_metadata_tax.rename({"host_lineage": "final_host_lineage"})

    uhvdb_metadata_species = (
        uhvdb_metadata_tax
            .group_by(["species_rep"])
            .agg([
                    pl.col("final_virus_taxonomy").value_counts(sort=True).first().struct.field("final_virus_taxonomy").alias("final_virus_taxonomy"),
                    pl.col("final_host_lineage").value_counts(sort=True).first().struct.field("final_host_lineage").alias("host_lineage"),
                    pl.col("final_virus_taxonomy").value_counts(sort=True).first().struct.field("count").alias("virus_taxonomy_count"),
                    pl.col("final_host_lineage").value_counts(sort=True).first().struct.field("count").alias("host_lineage_count"),
                    pl.len().alias("total_species_count"),
            ])
            .with_columns([
                (pl.col("virus_taxonomy_count") / pl.col("total_species_count")).alias("virus_taxonomy_proportion"),
                (pl.col("host_lineage_count") / pl.col("total_species_count")).alias("host_lineage_proportion"),
            ])
    )

    uhvdb_metadata_species.select(
        ["species_rep", "final_virus_taxonomy", "host_lineage"]
    ).write_csv(args.output, separator="\t", include_header=False)


if __name__ == "__main__":
    sys.exit(main())
