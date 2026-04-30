#!/usr/bin/env python
"""
Assemble UHVDB metadata and per-protein annotation tables from release TSVs.

Logic matches uhvdb_metadata.ipynb (Polars joins, taxopy host lineage, lifestyle,
protein-level annotations, genomovar-level aggregates).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import polars as pl

# Default filenames when using --input-dir (same names as the notebook test release).
RELEASE_FILES = {
    "seqhasher": "uhvdb_seqhasher.tsv.gz",
    "genomovars": "uhvdb_genomovars_info.tsv.gz",
    "species": "uhvdb_species_info.tsv.gz",
    "mapping": "uhvdb_mapping.tsv.gz",
    "classify": "uhvdb_classify.tsv.gz",
    "hqfilter": "uhvdb_hqfilter.tsv.gz",
    "hcfilter": "uhvdb_hcfilter.tsv.gz",
    "aaicluster": "uhvdb_aaicluster.tsv.gz",
    "taxonomy": "uhvdb_ictv_taxonomy.tsv.gz",
    "crispr": "uhvdb_crisprhost.tsv.gz",
    "phist": "uhvdb_phisthost.tsv.gz",
    "lifestyle": "uhvdb_lifestyle.tsv.gz",
    "proteinhash": "uhvdb_proteinhash.tsv.gz",
    "bakta": "uhvdb_bakta.tsv.gz",
    "foldseek": "uhvdb_foldseek.tsv.gz",
    "interproscan": "uhvdb_interproscan.tsv.gz",
    "card": "uhvdb_card.tsv.gz",
    "vfdb": "uhvdb_vfdb.tsv.gz",
    "pharokka": "uhvdb_pharokka.tsv.gz",
    "phold": "uhvdb_phold.tsv.gz",
    "empathi": "uhvdb_empathi.csv.gz",
}

DEFAULT_TAXDUMP_URL = (
    "https://github.com/shenwei356/gtdb-taxdump/releases/download/v0.6.0/gtdb-taxdump-R226.tar.gz"
)


def parse_args(args=None):
    description = (
        "Build uhvdb_metadata.tsv and uhvdb_protein_annotations.tsv from UHVDB release tables."
    )
    epilog = (
        "Example:\n"
        "  python uhvdb_build_metadata.py -d /path/to/uhvdb_test_release \\\n"
        "    -o uhvdb_metadata.tsv -a uhvdb_protein_annotations.tsv\n\n"
        "With --input-dir, these files are read if present (override with the matching flag):\n"
        + "\n".join(f"    {name}" for name in RELEASE_FILES.values())
    )

    parser = argparse.ArgumentParser(
        description=description,
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-d",
        "--input-dir",
        required=True,
        help="Directory containing release tables (default filenames below).",
    )
    parser.add_argument(
        "-o",
        "--output-metadata",
        required=True,
        help="Output path for merged metadata TSV (uhvdb_metadata.tsv).",
    )
    parser.add_argument(
        "-a",
        "--output-protein-annotations",
        required=True,
        help="Output path for per-protein annotation TSV (uhvdb_protein_annotations.tsv).",
    )
    parser.add_argument(
        "-f",
        "--seq-id-filter",
        default="UHGV",
        help="Substring filter on seqhasher original_id (notebook default: UHGV). Use empty string to disable.",
    )
    parser.add_argument(
        "-g",
        "--protein-id-filter",
        default="UHGV",
        help="Substring filter on proteinhash protein_id (notebook default: UHGV). Use empty string to disable.",
    )
    parser.add_argument(
        "--skip-host-lineage",
        action="store_true",
        help="Skip taxopy/GTDB step; final_host_lineage is set to null.",
    )
    parser.add_argument(
        "--taxdump-url",
        default=DEFAULT_TAXDUMP_URL,
        help="GTDB taxdump URL for taxopy (R226 default). Ignored if --taxdump-dir is set.",
    )
    parser.add_argument(
        "--taxdump-dir",
        default=None,
        help="Local taxdump directory for taxopy (uses files on disk instead of --taxdump-url).",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress summary prints to stderr.",
    )
    parser.add_argument("--version", action="version", version="1.0.0")

    # Optional path overrides (full path); if omitted, paths are input-dir / default name.
    for key, default_name in RELEASE_FILES.items():
        flag = f"--{key.replace('_', '-')}"
        parser.add_argument(
            flag,
            dest=f"path_{key}",
            metavar="PATH",
            default=None,
            help=f"Override path (default: INPUT_DIR/{default_name}).",
        )

    return parser.parse_args(args)


def _resolve_path(input_dir: Path, override: str | None, default_name: str) -> Path:
    if override:
        return Path(override)
    return input_dir / default_name


def _load_card(path: Path) -> pl.DataFrame:
    if not path.is_file():
        return pl.DataFrame(schema={"hash": pl.String, "card_acc": pl.String})
    try:
        return pl.read_csv(
            path,
            separator="\t",
            ignore_errors=True,
            has_header=False,
            columns=["column_1", "column_2"],
            new_columns=["hash", "card_acc"],
        )
    except Exception:
        return pl.DataFrame(schema={"hash": pl.String, "card_acc": pl.String})


def build_core_metadata(paths: dict[str, Path], seq_id_filter: str, quiet: bool) -> pl.DataFrame:
    seqhasher = pl.read_csv(paths["seqhasher"], separator="\t")
    if seq_id_filter:
        seqhasher = seqhasher.filter(pl.col("original_id").str.contains(seq_id_filter))

    genomovars = pl.read_csv(paths["genomovars"], separator="\t")
    species = pl.read_csv(paths["species"], separator="\t")
    mapping_info = pl.read_csv(paths["mapping"], separator="\t")

    if not quiet:
        print("Total seqs:", seqhasher.height, file=sys.stderr)
        print("Unique seq IDs:", seqhasher["original_id"].n_unique(), file=sys.stderr)
        print("Unique hashes:", seqhasher.select("hash").n_unique(), file=sys.stderr)

    seqhash_reps = (
        seqhasher.filter(pl.col("original_id").is_in(set(mapping_info["original_id"])))
        .unique("original_id")
        .rename({"original_id": "seqhash_rep"})
    )

    classify = (
        pl.read_csv(paths["classify"], separator="\t")
        .unique("uhvdb_id")[
            [
                "uhvdb_id",
                "topology",
                "n_genes",
                "genetic_code",
                "virus_score",
                "n_hallmarks",
                "contig_length",
                "provirus",
                "proviral_length",
                "viral_genes",
                "host_genes",
                "completeness",
                "completeness_method",
                "kmer_freq",
                "Prediction",
                "Score",
                "uhvdb_virus_classification",
                "source_db",
            ]
        ]
    )
    hqfilter = (
        pl.read_csv(paths["hqfilter"], separator="\t")
        .unique("uhvdb_id")[
            [
                "uhvdb_id",
                "aai_expected_length",
                "aai_completeness",
                "aai_confidence",
                "aai_error",
                "aai_num_hits",
                "aai_top_hit",
                "aai_id",
                "aai_af",
            ]
        ]
    )
    hcfilter = pl.read_csv(paths["hcfilter"], separator="\t").unique("uhvdb_id")
    aaicluster = (
        pl.read_csv(paths["aaicluster"], separator="\t").with_columns(
            [pl.col("uhvdb_id").str.split(":").list.get(-1).alias("uhvdb_id")]
        )
    )
    taxonomy_df = (
        pl.read_csv(paths["taxonomy"], separator="\t")
        .sort("normscore", descending=True)
        .unique("uhvdb_id", maintain_order=True)[
            [
                "uhvdb_id",
                "taxonomy",
                "ref",
                "normscore",
                "Class",
                "Order",
                "Family",
                "Genus",
                "Species",
            ]
        ]
        .rename(
            {
                "taxonomy": "genomad_taxonomy",
                "ref": "ictv_ref",
                "normscore": "ictv_proteinsimilarity",
                "Class": "ictv_class",
                "Order": "ictv_order",
                "Family": "ictv_family",
                "Genus": "ictv_genus",
                "Species": "ictv_species",
            }
        )
    )
    crispr_df = (
        pl.read_csv(paths["crispr"], separator="\t")
        .unique(["uhvdb_id", "rank"])
        .group_by("uhvdb_id")
        .agg(
            [
                pl.col("top_taxonomy").filter(pl.col("rank") == "species").first().alias("crispr_gtdb_r220_species"),
                pl.col("total_connections").filter(pl.col("rank") == "species").first().alias("crispr_species_connections"),
                pl.col("agreement").filter(pl.col("rank") == "species").first().alias("crispr_species_agreement"),
                pl.col("top_taxonomy").filter(pl.col("rank") == "genus").first().alias("crispr_gtdb_r220_genus"),
                pl.col("total_connections").filter(pl.col("rank") == "genus").first().alias("crispr_genus_connections"),
                pl.col("agreement").filter(pl.col("rank") == "genus").first().alias("crispr_genus_agreement"),
                pl.col("top_taxonomy").filter(pl.col("rank") == "family").first().alias("crispr_gtdb_r220_family"),
                pl.col("total_connections").filter(pl.col("rank") == "family").first().alias("crispr_family_connections"),
                pl.col("agreement").filter(pl.col("rank") == "family").first().alias("crispr_family_agreement"),
            ]
        )
    )
    phist_df = (
        pl.read_csv(paths["phist"], separator="\t")
        .unique(["uhvdb_id", "rank"])
        .group_by("uhvdb_id")
        .agg(
            [
                pl.col("consensus_taxonomy")
                .filter(pl.col("rank") == "species")
                .first()
                .str.replace("s__", "")
                .alias("phist_gtdb_r226_species"),
                pl.col("total_connections").filter(pl.col("rank") == "species").first().alias("phist_species_connections"),
                pl.col("agreement").filter(pl.col("rank") == "species").first().alias("phist_species_agreement"),
                pl.col("consensus_taxonomy")
                .filter(pl.col("rank") == "genus")
                .first()
                .str.replace("g__", "")
                .alias("phist_gtdb_r226_genus"),
                pl.col("total_connections").filter(pl.col("rank") == "genus").first().alias("phist_genus_connections"),
                pl.col("agreement").filter(pl.col("rank") == "genus").first().alias("phist_genus_agreement"),
                pl.col("consensus_taxonomy")
                .filter(pl.col("rank") == "family")
                .first()
                .str.replace("f__", "")
                .alias("phist_gtdb_r226_family"),
                pl.col("total_connections").filter(pl.col("rank") == "family").first().alias("phist_family_connections"),
                pl.col("agreement").filter(pl.col("rank") == "family").first().alias("phist_family_agreement"),
            ]
        )
    )

    uhvdb_metadata1 = (
        seqhasher.join(seqhash_reps, on="hash", how="left")
        .join(mapping_info, left_on="seqhash_rep", right_on="original_id", how="left")
        .rename({"new_id": "uhvdb_id"})
        .join(classify.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .with_columns([pl.lit("Unspecified").alias("db_type"), pl.lit("Other").alias("body_site")])
        .join(hqfilter.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .join(hcfilter.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .join(
            genomovars[["uhvdb_id", "votu_rep", "cluster_id"]].unique("uhvdb_id"),
            on="uhvdb_id",
            how="left",
        )
        .rename({"votu_rep": "genomovar_rep", "cluster_id": "genomovar_cluster_id"})
        .join(
            species[["uhvdb_id", "votu_rep", "cluster_id"]].unique("uhvdb_id"),
            left_on="genomovar_rep",
            right_on="uhvdb_id",
            how="left",
        )
        .rename({"cluster_id": "species_cluster_id", "votu_rep": "species_rep"})
        .join(aaicluster.unique("uhvdb_id"), left_on="species_rep", right_on="uhvdb_id", how="left")
        .join(taxonomy_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .join(crispr_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .join(phist_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
        .with_columns(
            pl.col(
                [
                    "phist_species_connections",
                    "crispr_species_connections",
                    "phist_genus_connections",
                    "crispr_genus_connections",
                    "phist_family_connections",
                    "crispr_family_connections",
                ]
            ).fill_null(0)
        )
        .with_columns(
            [
                pl.when(
                    (pl.col("phist_species_connections") >= pl.col("crispr_species_connections"))
                    & (pl.col("phist_species_connections") > 0)
                )
                .then(pl.col("phist_gtdb_r226_species"))
                .when(pl.col("phist_species_connections") < pl.col("crispr_species_connections"))
                .then(pl.col("crispr_gtdb_r220_species"))
                .when(
                    (pl.col("phist_genus_connections") >= pl.col("crispr_genus_connections"))
                    & (pl.col("phist_genus_connections") > 0)
                )
                .then(pl.col("phist_gtdb_r226_genus"))
                .when(pl.col("phist_genus_connections") < pl.col("crispr_genus_connections"))
                .then(pl.col("crispr_gtdb_r220_genus"))
                .when(
                    (pl.col("phist_family_connections") >= pl.col("crispr_family_connections"))
                    & (pl.col("phist_family_connections") > 0)
                )
                .then(pl.col("phist_gtdb_r226_family"))
                .when(pl.col("phist_family_connections") < pl.col("crispr_family_connections"))
                .then(pl.col("crispr_gtdb_r220_family"))
                .otherwise(pl.lit(None))
                .alias("final_host_pred"),
            ]
        )
    )

    if not quiet:
        print("Total unique seqs in metadata:", uhvdb_metadata1.height, file=sys.stderr)
        print("Unique UHVDB IDs in metadata:", uhvdb_metadata1["uhvdb_id"].n_unique(), file=sys.stderr)
        print("Unique genomovar reps in metadata:", uhvdb_metadata1["genomovar_rep"].n_unique(), file=sys.stderr)
        print("Unique species reps in metadata:", uhvdb_metadata1["species_rep"].n_unique(), file=sys.stderr)

    return uhvdb_metadata1


def add_host_lineage(
    uhvdb_metadata1: pl.DataFrame,
    taxdump_url: str,
    taxdump_dir: str | None,
    skip: bool,
) -> pl.DataFrame:
    if skip:
        return uhvdb_metadata1.with_columns(pl.lit(None).cast(pl.String).alias("final_host_lineage"))

    import taxopy

    if taxdump_dir:
        taxdb_r226 = taxopy.TaxDb(taxdump_dir=taxdump_dir)
    else:
        taxdb_r226 = taxopy.TaxDb(taxdump_url=taxdump_url)

    unique_final_species = (
        uhvdb_metadata1.select("final_host_pred").drop_nulls().unique().to_series().to_list()
    )

    rank_prefix = [
        ("superkingdom", "s__"),
        ("phylum", "p__"),
        ("class", "c__"),
        ("order", "o__"),
        ("family", "f__"),
        ("genus", "g__"),
        ("species", "s__"),
    ]

    species_to_lineage: dict[str, str] = {}
    for sp in unique_final_species:
        taxids = taxopy.taxid_from_name(sp, taxdb_r226)
        if not taxids:
            continue
        taxid = taxids[0]
        taxon = taxopy.Taxon(taxid, taxdb_r226)
        rank_name = taxon.rank_name_dictionary
        lineage_parts = [
            f"{prefix}{rank_name[rank]}"
            for rank, prefix in rank_prefix
            if rank in rank_name and rank_name[rank] is not None
        ]
        species_to_lineage[sp] = ";".join(lineage_parts)

    return uhvdb_metadata1.with_columns(
        [
            pl.col("final_host_pred")
            .replace(species_to_lineage)
            .str.replace(r"^s__", "d__")
            .alias("final_host_lineage"),
        ]
    )


def add_lifestyle(uhvdb_metadata2: pl.DataFrame, lifestyle_path: Path) -> pl.DataFrame:
    lifestyle = (
        pl.read_csv(lifestyle_path, separator="\t")
        .unique("uhvdb_id")
        .with_columns(
            [
                pl.when((pl.col("topology") == "Provirus") | (pl.col("provirus") == "Yes"))
                .then(pl.lit("integrated"))
                .otherwise(pl.lit("unintegrated"))
                .alias("integration_status")
            ]
        )[
            [
                "uhvdb_id",
                "integration_status",
                "temperate",
                "phrog_integration_excision",
                "empathi_integration",
            ]
        ]
        .rename({"temperate": "bacphlip_temperate_score"})
    )
    return uhvdb_metadata2.join(lifestyle.unique("uhvdb_id"), on="uhvdb_id", how="left")


def build_protein_annotations(paths: dict[str, Path], protein_id_filter: str) -> pl.DataFrame:
    prothash = (
        pl.read_csv(paths["proteinhash"], separator="\t")
        .unique("protein_id")
        .with_columns([pl.col("protein_id").str.replace(r"_[^_]*$", "").alias("genomovar_rep")])
    )
    if protein_id_filter:
        prothash = prothash.filter(pl.col("protein_id").str.contains(protein_id_filter))

    bakta = pl.read_csv(
        paths["bakta"],
        separator="\t",
        columns=["Locus Tag", "Accession"],
        new_columns=["hash", "bakta_acc"],
        null_values=["-"],
        skip_rows=5,
        ignore_errors=True,
    )
    v5_foldseek = pl.read_csv(
        paths["foldseek"],
        separator="\t",
        has_header=False,
        columns=["column_1", "column_2"],
        new_columns=["hash", "foldseek_acc"],
    )
    v5_ips = (
        pl.read_csv(
            paths["interproscan"],
            separator="\t",
            ignore_errors=True,
            has_header=False,
            columns=["column_1", "column_5"],
            new_columns=["hash", "ips_id"],
        )
        .group_by("hash")
        .agg(pl.col("ips_id").cast(pl.String).str.join(",").alias("ips_id"))
    )
    v5_card = _load_card(paths["card"])
    v5_vfdb = pl.read_csv(
        paths["vfdb"],
        separator="\t",
        ignore_errors=True,
        has_header=False,
        columns=["column_1", "column_2"],
        new_columns=["hash", "vfdb_acc"],
    )
    v5_pharokka = (
        pl.read_csv(
            paths["pharokka"],
            separator="\t",
            ignore_errors=True,
            columns=["ID", "annot", "category"],
            new_columns=["hash", "pharokka_annot", "pharokka_category"],
        )
        .filter(pl.col("pharokka_annot") != "hypothetical protein")
    )
    v5_phold = (
        pl.read_csv(
            paths["phold"],
            separator="\t",
            ignore_errors=True,
            columns=["cds_id", "function", "product"],
            new_columns=["hash", "phold_category", "phold_annot"],
        )
        .filter(pl.col("phold_category") != "unknown function")
    )
    v5_empathi = pl.read_csv(
        paths["empathi"],
        ignore_errors=True,
        columns=["", "Annotation"],
        new_columns=["hash", "empathi_annot"],
    )

    return (
        prothash.join(bakta, on="hash", how="left")
        .join(v5_foldseek, on="hash", how="left")
        .join(v5_ips, on="hash", how="left")
        .join(v5_card, on="hash", how="left")
        .join(v5_vfdb, on="hash", how="left")
        .join(v5_pharokka, on="hash", how="left")
        .join(v5_phold, on="hash", how="left")
        .join(v5_empathi, on="hash", how="left")
    )


def prot_annot_by_genomovar(v5_prot_annot_df: pl.DataFrame, genomovar_reps: pl.Series) -> pl.DataFrame:
    gset = set(genomovar_reps.drop_nulls().unique().to_list())
    return (
        v5_prot_annot_df.group_by("genomovar_rep")
        .agg(
            [
                pl.len().alias("num_proteins"),
                (
                    (pl.col("bakta_acc").is_not_null())
                    | (pl.col("foldseek_acc").is_not_null())
                    | (pl.col("ips_id").is_not_null())
                )
                .sum()
                .alias("num_uniprot_ips"),
                (pl.col("card_acc").is_not_null()).sum().alias("num_card"),
                (pl.col("vfdb_acc").is_not_null()).sum().alias("num_vfdb"),
                (
                    (pl.col("pharokka_category").str.contains("tail"))
                    | (pl.col("phold_category").str.contains("tail"))
                    | (pl.col("empathi_annot").str.contains("tail"))
                )
                .sum()
                .alias("num_tail"),
                (
                    (pl.col("pharokka_category").str.contains("head"))
                    | (pl.col("phold_category").str.contains("head"))
                    | (pl.col("empathi_annot").str.contains("capsid"))
                )
                .sum()
                .alias("num_capsid"),
                (
                    (pl.col("pharokka_category").str.contains("lysis"))
                    | (pl.col("phold_category").str.contains("lysis"))
                    | (pl.col("empathi_annot").str.contains("lysis"))
                )
                .sum()
                .alias("num_lysis"),
                (
                    ((pl.col("pharokka_annot") == "major head protein").sum() == 1)
                    | ((pl.col("phold_category") == "major head protein").sum() == 1)
                    | ((pl.col("empathi_annot") == "pvp|capsid|major_capsid").sum() == 1)
                )
                .sum()
                .alias("mcp_hallmark"),
                (
                    ((pl.col("pharokka_annot") == "terminase large subunit").sum() == 1)
                    | ((pl.col("phold_category") == "terminase large subunit").sum() == 1)
                    | ((pl.col("empathi_annot") == "DNA-associated|terminase|packaging_assembly").sum() == 1)
                )
                .sum()
                .alias("terl_hallmark"),
                (
                    ((pl.col("pharokka_annot") == "portal protein").sum() == 1)
                    | ((pl.col("phold_category") == "portal protein").sum() == 1)
                    | ((pl.col("empathi_annot") == "pvp|portal").sum() == 1)
                )
                .sum()
                .alias("portal_hallmark"),
            ]
        )
        .filter(pl.col("genomovar_rep").is_in(gset))
        .unique("genomovar_rep")
    )


def main(args=None):
    args = parse_args(args)
    input_dir = Path(args.input_dir).resolve()

    paths: dict[str, Path] = {}
    for key, default_name in RELEASE_FILES.items():
        override = getattr(args, f"path_{key}")
        paths[key] = _resolve_path(input_dir, override, default_name)

    uhvdb_metadata1 = build_core_metadata(paths, args.seq_id_filter, args.quiet)
    uhvdb_metadata2 = add_host_lineage(
        uhvdb_metadata1,
        args.taxdump_url,
        args.taxdump_dir,
        args.skip_host_lineage,
    )
    uhvdb_metadata3 = add_lifestyle(uhvdb_metadata2, paths["lifestyle"])

    v5_prot_annot_df = build_protein_annotations(paths, args.protein_id_filter)
    out_annot = Path(args.output_protein_annotations).resolve()
    out_annot.parent.mkdir(parents=True, exist_ok=True)
    v5_prot_annot_df.write_csv(out_annot, separator="\t")

    prot_agg = prot_annot_by_genomovar(v5_prot_annot_df, uhvdb_metadata3["genomovar_rep"])
    uhvdb_metadata4 = uhvdb_metadata3.join(prot_agg, on="genomovar_rep", how="left")

    out_meta = Path(args.output_metadata).resolve()
    out_meta.parent.mkdir(parents=True, exist_ok=True)
    uhvdb_metadata4.write_csv(out_meta, separator="\t")

    if not args.quiet:
        print(f"Wrote {out_annot}", file=sys.stderr)
        print(f"Wrote {out_meta}", file=sys.stderr)


if __name__ == "__main__":
    main()
