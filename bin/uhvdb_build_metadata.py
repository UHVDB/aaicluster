#!/usr/bin/env python

import argparse

import polars as pl
import taxopy

INPUT_DIR = "./"

DEFAULT_TAXDUMP_URL = (
    "https://github.com/shenwei356/gtdb-taxdump/releases/download/v0.6.0/gtdb-taxdump-R226.tar.gz"
)


def parse_args(args=None):
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-d",
        "--input-dir",
        required=True,
        help="Directory containing release tables (default filenames below).",
    )
    parser.add_argument(
        "-u",
        "--uhvdb-metadata",
        required=False,
        help="Path to existing UHVDB metadata TSV file to update.",
    )
    parser.add_argument(
        "-p",
        "--uhvdb-protein-annotations",
        required=False,
        help="Path to existing UHVDB protein annotations TSV file to update.",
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
    parser.add_argument("--version", action="version", version="1.0.0")

    return parser.parse_args(args)


def create_base_metadata(args):
    # load input files
    seqhasher = pl.read_csv(
        INPUT_DIR + "hq_hc_viruses_seqhasher.tsv.gz",
        separator="\t",
    )
    mapping_info = pl.read_csv(
        INPUT_DIR + "new_hq_hc_viruses_mapping.tsv.gz",
        separator="\t",
    )
    seqhash_reps = (
        seqhasher
            .filter(pl.col("original_id").is_in(set(mapping_info["original_id"])))
            .unique("original_id")
            .rename({"original_id": "seqhash_rep"})
    )
    genomovars = pl.read_csv(
        INPUT_DIR + "hq_hc_genomovars_info.tsv.gz",
        separator="\t",
    )
    species = pl.read_csv(
        INPUT_DIR + "hq_hc_species_info.tsv.gz",
        separator="\t",
    )
    aaicluster = pl.read_csv(
        INPUT_DIR + "hq_hc_species_aai_clusters.tsv.gz",
        separator="\t",
    )

    # load classify information
    classify_cols = [
        "uhvdb_id", "topology", "n_genes", "genetic_code", "virus_score",
        "n_hallmarks", "contig_length", "provirus", "proviral_length", "viral_genes",
        "host_genes", "completeness", "completeness_method", "kmer_freq", "Prediction",
        "Score", "uhvdb_virus_classification", "source_db", "db_type", "body_site"
    ]
    classify_df = pl.concat([
        pl.read_csv(INPUT_DIR + "new_uhvdb_classify.tsv.gz", separator="\t", columns=classify_cols).unique("uhvdb_id"),
        pl.read_csv(args.uhvdb_metadata, separator="\t", columns=['original_id'] + classify_cols).unique('uhvdb_id').filter(pl.col('original_id').is_in(set(seqhasher['original_id']))).drop('original_id')
    ], how='vertical_relaxed')
    classify_df

    # load hqfilter information
    hqfilter_cols = [
        "uhvdb_id", "aai_expected_length", "aai_completeness", "aai_confidence", "aai_error",
        "aai_num_hits", "aai_top_hit", "aai_id", "aai_af",
    ]
    hqfilter_df = pl.concat([
        pl.read_csv(INPUT_DIR + "new_uhvdb_hqfilter.tsv.gz", separator="\t", columns=hqfilter_cols).unique("uhvdb_id"),
        pl.read_csv(args.uhvdb_metadata, separator="\t", columns=['original_id'] + hqfilter_cols).unique('uhvdb_id').filter(pl.col('original_id').is_in(set(seqhasher['original_id']))).drop('original_id')
    ], how='vertical_relaxed')

    # load hcfilter information
    hcfilter_df = pl.concat([
        pl.read_csv(INPUT_DIR + "new_uhvdb_hcfilter.tsv.gz", separator="\t", null_values=["NA"], schema_overrides={"virus_hallmarks": pl.Int64, "plasmid_hallmarks": pl.Int64}).unique("uhvdb_id"),
        pl.read_csv(args.uhvdb_metadata, separator="\t", null_values=["NA"], columns=['original_id', 'uhvdb_id', 'virus_hallmarks', 'plasmid_hallmarks']).unique('uhvdb_id').filter(pl.col('original_id').is_in(set(seqhasher['original_id']))).drop('original_id')
    ], how='vertical_relaxed')

    # combine classification and clustering metadata
    uhvdb_metadata_df1 = (
        pl.concat([
            seqhasher.join(seqhash_reps, on="hash", how="inner").join(mapping_info, left_on="seqhash_rep", right_on="original_id", how="inner").rename({"new_id": "uhvdb_id"}),
            pl.read_csv(args.uhvdb_metadata, separator="\t", columns=['original_id', 'hash', 'seqhash_rep', 'uhvdb_id']).unique('uhvdb_id').filter(pl.col('original_id').is_in(set(seqhasher['original_id'])))
        ], how='vertical_relaxed')
            .join(classify_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
            .join(hqfilter_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
            .join(hcfilter_df.unique("uhvdb_id"), on="uhvdb_id", how="left")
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
    )
    return uhvdb_metadata_df1


def add_taxonomy(metadata_df, args):
    # load taxonomy data
    taxonomy_df1 = (
        pl.read_csv(INPUT_DIR + "new_genomovars_ictv_taxonomy.tsv.gz",separator="\t")
            .with_columns([pl.col('normscore').fill_null(0)])
            .sort('normscore', descending=True)
            .unique('uhvdb_id', maintain_order=True)
            .rename({
                "taxonomy": "genomad_taxonomy",
                "ref": "ictv_ref",
                "normscore": "ictv_proteinsimilarity",
                "Class": "ictv_class",
                "Order": "ictv_order",
                "Family": "ictv_family",
                "Genus": "ictv_genus",
                "Species": "ictv_species",
            })
    )
    taxonomy_df2 = pl.concat([
        taxonomy_df1,
        pl.read_csv(args.uhvdb_metadata, separator="\t", columns=taxonomy_df1.columns)
            .filter(pl.col('uhvdb_id').is_in(set(metadata_df['genomovar_rep'])))
            .filter(~pl.col('uhvdb_id').is_in(set(taxonomy_df1['uhvdb_id'])))[taxonomy_df1.columns]
    ], how='vertical_relaxed')

    # combine new and existing taxonomy information
    metadata_df2 = (
        metadata_df.join(taxonomy_df2, left_on="genomovar_rep", right_on="uhvdb_id", how="left")
    )
    return metadata_df2


def add_host_predictions(metadata_df, args):
    # load host annotation data
    crisprhost_df1 = (
        pl.read_csv(INPUT_DIR + "new_genomovars_crisprhost.tsv.gz", separator="\t")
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
    crisprhost_df2 = pl.concat([
        crisprhost_df1,
        pl.read_csv(args.uhvdb_metadata, separator="\t", columns=crisprhost_df1.columns)
            .filter(pl.col('uhvdb_id').is_in(set(metadata_df['genomovar_rep'])))
            .filter(~pl.col('uhvdb_id').is_in(set(crisprhost_df1['uhvdb_id'])))
    ], how='vertical_relaxed')

    phisthost_df1 = (
        pl.read_csv(INPUT_DIR + "new_genomovars_phisthost.tsv.gz", separator="\t")
        .group_by("uhvdb_id")
        .agg([
            pl.col("consensus_taxonomy").filter(pl.col("rank") == "species").first().str.replace("s__", "").alias("phist_gtdb_r226_species"),
            pl.col("total_connections").filter(pl.col("rank") == "species").first().alias("phist_species_connections"),
            pl.col("agreement").filter(pl.col("rank") == "species").first().alias("phist_species_agreement"),
            pl.col("consensus_taxonomy").filter(pl.col("rank") == "genus").first().str.replace("g__", "").alias("phist_gtdb_r226_genus"),
            pl.col("total_connections").filter(pl.col("rank") == "genus").first().alias("phist_genus_connections"),
            pl.col("agreement").filter(pl.col("rank") == "genus").first().alias("phist_genus_agreement"),
            pl.col("consensus_taxonomy").filter(pl.col("rank") == "family").first().str.replace("f__", "").alias("phist_gtdb_r226_family"),
            pl.col("total_connections").filter(pl.col("rank") == "family").first().alias("phist_family_connections"),
            pl.col("agreement").filter(pl.col("rank") == "family").first().alias("phist_family_agreement"),
        ])
        .with_columns([
            pl.col('phist_species_agreement').cast(pl.Float64),
            pl.col('phist_genus_agreement').cast(pl.Float64),
            pl.col('phist_family_agreement').cast(pl.Float64),
        ])
    )
    phisthost_df2 = pl.concat([
        phisthost_df1,
        pl.read_csv(args.uhvdb_metadata, separator="\t", columns=phisthost_df1.columns)
            .filter(pl.col('uhvdb_id').is_in(set(metadata_df['genomovar_rep'])))
            .filter(~pl.col('uhvdb_id').is_in(set(phisthost_df1['uhvdb_id'])))
    ], how='vertical_relaxed')

    # get final host prediction
    combined_host_df1 = (
        crisprhost_df2
            .join(phisthost_df2, on="uhvdb_id", how="left")
            .with_columns([
                pl.col('phist_species_connections').cast(pl.Int64),
                pl.col('crispr_species_connections').cast(pl.Int64),
                pl.col('phist_genus_connections').cast(pl.Int64),
                pl.col('crispr_genus_connections').cast(pl.Int64),
                pl.col('phist_family_connections').cast(pl.Int64),
                pl.col('crispr_family_connections').cast(pl.Int64),
            ])
            .with_columns([
                pl.when((pl.col("phist_species_connections") >= pl.col("crispr_species_connections")) & (pl.col("phist_species_connections") > 0)).then(pl.col("phist_gtdb_r226_species"))
                .when(pl.col("phist_species_connections") < pl.col("crispr_species_connections")).then(pl.col("crispr_gtdb_r220_species"))
                .when((pl.col("phist_genus_connections") >= pl.col("crispr_genus_connections")) & (pl.col("phist_genus_connections") > 0)).then(pl.col("phist_gtdb_r226_genus"))
                .when(pl.col("phist_genus_connections") < pl.col("crispr_genus_connections")).then(pl.col("crispr_gtdb_r220_genus"))
                .when((pl.col("phist_family_connections") >= pl.col("crispr_family_connections")) & (pl.col("phist_family_connections") > 0)).then(pl.col("phist_gtdb_r226_family"))
                .when(pl.col("phist_family_connections") < pl.col("crispr_family_connections")).then(pl.col("crispr_gtdb_r220_family"))
                .otherwise(pl.lit(None))
                .alias("final_host_pred")
            ])
    )
    
    # convert host prediction to lineage
    taxdb_r226 = taxopy.TaxDb(taxdump_url=DEFAULT_TAXDUMP_URL)

    unique_final_species = (
        combined_host_df1.select("final_host_pred").drop_nulls().unique().to_series().to_list()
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

    combined_host_df2 = (
        combined_host_df1
            .with_columns([
                pl.col("final_host_pred").replace(species_to_lineage).str.replace(r"^s__", "d__").alias("final_host_lineage"),
            ])
    )

    # combine new and existing host predictions
    metadata_df2 = (
        metadata_df
            .join(combined_host_df2, left_on="genomovar_rep", right_on="uhvdb_id", how="left")
    )
    return metadata_df2


def add_protein_annotations(metadata_df, args):
    # load protein data
    prothash_df = (
        pl.read_csv(INPUT_DIR + "hq_hc_genomovars_prothash.tsv.gz", separator="\t")
        .unique("protein_id")
        .with_columns([pl.col("protein_id").str.replace(r"_[^_]*$", "").alias("genomovar_rep")])
    )
    bakta_df = pl.read_csv(
        INPUT_DIR + "new_proteins_bakta.tsv.gz",
        separator="\t",
        columns=["Locus Tag", "Accession"],
        new_columns=["hash", "bakta_acc"],
        null_values=["-"],
        skip_rows=5,
        ignore_errors=True,
    )
    foldseek_df = pl.read_csv(
        INPUT_DIR + "new_proteins_foldseek.tsv.gz",
        separator="\t",
        has_header=False,
        columns=["column_1", "column_2"],
        new_columns=["hash", "foldseek_acc"],
    )
    ips_df = (
        pl.read_csv(
            INPUT_DIR + "new_proteins_interproscan.tsv.gz",
            separator="\t",
            ignore_errors=True,
            has_header=False,
            columns=["column_1", "column_5"],
            new_columns=["hash", "ips_id"],
        )
        .group_by("hash")
        .agg(pl.col("ips_id").cast(pl.String).str.join(",").alias("ips_id"))
    )
    try:
        card_df = pl.read_csv(
            INPUT_DIR + "new_proteins_card.tsv.gz",
            separator="\t",
            ignore_errors=True,
            has_header=False,
            columns=["column_1", "column_2"],
            new_columns=["hash", "card_acc"],
        )
    except Exception:
        card_df = pl.DataFrame(schema={"hash": pl.String, "card_acc": pl.String})

    try:
        vfdb_df = pl.read_csv(
            INPUT_DIR + "new_proteins_vfdb.tsv.gz",
            separator="\t",
            ignore_errors=True,
            has_header=False,
            columns=["column_1", "column_2"],
            new_columns=["hash", "vfdb_acc"],
        )
    except Exception:
        vfdb_df = pl.DataFrame(schema={"hash": pl.String, "vfdb_acc": pl.String})
    pharokka_df = (
        pl.read_csv(
            INPUT_DIR + "new_proteins_pharokka.tsv.gz",
            separator="\t",
            ignore_errors=True,
            columns=["ID", "annot", "category"],
            new_columns=["hash", "pharokka_annot", "pharokka_category"],
        )
        .filter(pl.col("pharokka_annot") != "hypothetical protein")
    )
    phold_df = (
        pl.read_csv(
            INPUT_DIR + "new_proteins_phold.tsv.gz",
            separator="\t",
            ignore_errors=True,
            columns=["cds_id", "function", "product"],
            new_columns=["hash", "phold_category", "phold_annot"],
        )
        .filter(pl.col("phold_category") != "unknown function")
    )
    empathi_df = (
        pl.read_csv(
            INPUT_DIR + "new_proteins_empathi.csv.gz",
            ignore_errors=True,
            columns=["", "Annotation"],
            new_columns=["hash", "empathi_annot"],
        )
    )

    # combine protein annotations
    combined_protein_annotations_df1 = (
        prothash_df
            .join(bakta_df, on="hash", how="inner")
            .join(foldseek_df, on="hash", how="left")
            .join(ips_df, on="hash", how="left")
            .join(card_df, on="hash", how="left")
            .join(vfdb_df, on="hash", how="left")
            .join(pharokka_df, on="hash", how="left")
            .join(phold_df, on="hash", how="left")
            .join(empathi_df, on="hash", how="left")
    )

    # combine new and existing protein annotations
    combined_protein_annotations_df2 = (
        pl.concat([
            combined_protein_annotations_df1,
            pl.read_csv(args.uhvdb_protein_annotations, separator="\t")
            .filter(pl.col('genomovar_rep').is_in(set(metadata_df['genomovar_rep'])))
            .filter(~pl.col('genomovar_rep').is_in(set(combined_protein_annotations_df1['hash'])))
    ], how='vertical_relaxed')
    )

    # write out protein annotations
    combined_protein_annotations_df2.write_csv(args.output_protein_annotations, separator="\t")

    combined_protein_annotations_df3 = (
        combined_protein_annotations_df2
            .group_by("genomovar_rep")
            .agg([
                pl.len().alias("num_proteins"),
                ((pl.col("bakta_acc").is_not_null()) | (pl.col("foldseek_acc").is_not_null()) | (pl.col("ips_id").is_not_null())).sum().alias("num_uniprot_ips"),
                (pl.col("card_acc").is_not_null()).sum().alias("num_card"),
                (pl.col("vfdb_acc").is_not_null()).sum().alias("num_vfdb"),
                ((pl.col('pharokka_category') == 'integration and excision') | (pl.col('phold_category') == 'integration and excision') | (pl.col('empathi_annot').str.contains('integration'))).sum().alias("num_integrase_excision"),
                ((pl.col("pharokka_category").fill_null("").str.contains("tail")) | (pl.col("phold_category").fill_null("").str.contains("tail")) | (pl.col("empathi_annot").fill_null("").str.contains("tail"))).sum().alias("num_tail"),
                ((pl.col("pharokka_category").fill_null("").str.contains("head")) | (pl.col("phold_category").fill_null("").str.contains("head")) | (pl.col("empathi_annot").fill_null("").str.contains("capsid"))).sum().alias("num_capsid"),
                ((pl.col("pharokka_category").fill_null("").str.contains("lysis")) | (pl.col("phold_category").fill_null("").str.contains("lysis")) | (pl.col("empathi_annot").fill_null("").str.contains("lysis"))).sum().alias("num_lysis"),
                (((pl.col("pharokka_annot") == "major head protein").sum() == 1) | ((pl.col("phold_category") == "major head protein").sum() == 1) | ((pl.col("empathi_annot") == "pvp|capsid|major_capsid").sum() == 1)).sum().alias("mcp_hallmark"),
                (((pl.col("pharokka_annot") == "terminase large subunit").sum() == 1) | ((pl.col("phold_category") == "terminase large subunit").sum() == 1) | ((pl.col("empathi_annot") == "DNA-associated|terminase|packaging_assembly").sum() == 1)).sum().alias("terl_hallmark"),
                (((pl.col("pharokka_annot") == "portal protein").sum() == 1) | ((pl.col("phold_category") == "portal protein").sum() == 1) | ((pl.col("empathi_annot") == "pvp|portal").sum() == 1)).sum().alias("portal_hallmark"),
            ])
    )

    # add protein annotations to metadata
    metadata_df2 = (
        metadata_df
            .join(combined_protein_annotations_df3, left_on="genomovar_rep", right_on="genomovar_rep", how="left")
    )
    
    # write out metadata
    metadata_df2.write_csv(args.output_metadata, separator="\t")


def main(args=None):
    args = parse_args(args)
    
    # create base metadata
    uhvdb_metadata_df1 = create_base_metadata(args)
    # add taxonomy information
    uhvdb_metadata_df2 = add_taxonomy(uhvdb_metadata_df1, args)
    # add host predictions
    uhvdb_metadata_df3 = add_host_predictions(uhvdb_metadata_df2, args)
    # add protein annotations and write out metadata
    add_protein_annotations(uhvdb_metadata_df3, args)

if __name__ == "__main__":
    main()
