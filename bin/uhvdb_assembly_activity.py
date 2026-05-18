#!/usr/bin/env python

### load packages
import argparse
import joblib
import math
import sys

import polars as pl
import pandas as pd
import numpy as np


def parse_args(args=None):
    description = "Build Sylph-style taxonomy metadata from UHVDB metadata TSV."
    epilog = "Example usage: python uhvdb_to_sylphtax.py --help"

    parser = argparse.ArgumentParser(description=description, epilog=epilog)
    parser.add_argument(
        "-m",
        "--uhvdb_metadata",
        help="Path to UHVDB metadata TSV (e.g. uhvdb_v5_final_metadata.tsv.gz).",
    )
    parser.add_argument(
        "-c",
        "--coverm",
        help="Path to coverm TSV (e.g. coverm_contig.tsv.gz).",
    )
    parser.add_argument(
        "-s",
        "--sylph_tax",
        help="Path to Sylph taxonomy TSV (e.g. sylph_tax.tsv.gz).",
    )
    parser.add_argument(
        "-r",
        "--reference_activity",
        help="Path to reference activity TSV (e.g. reference_activity.tsv.gz).",
    )
    parser.add_argument(
        "--mvirs",
        help="Path to mVIRs FASTA file (e.g. mvirs.fasta.gz).",
    )
    parser.add_argument(
        "-pr",
        "--propagate",
        help="Path to Propagate TSV (e.g. propagate.tsv.gz).",
    )
    parser.add_argument(
        "-cl",
        "--classify",
        help="Path to classify TSV (e.g. classify.tsv.gz).",
    )
    parser.add_argument(
        "-nw",
        "--new2all",
        help="Path to new2all TSV (e.g. new2all.tsv.gz).",
    )
    parser.add_argument(
        "-p",
        "--model_path",
        help="Path to model file (e.g. phage_activity_model_full.joblib).",
    )
    parser.add_argument(
        "-md",
        "--metadata_path",
        help="Path to metadata file (e.g. phage_model_metadata_full.joblib).",
    )
    parser.add_argument(
        "-sid",
        "--sample_id",
        help="Sample ID (e.g. samplesheet_se_fastq).",
    )
    parser.add_argument(
        "-g",
        "--group",
        help="Coassembly or co-analysis group (e.g. group1).",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output TSV for Sylph (species_rep, final_virus_taxonomy, host_lineage; no header).",
    )
    parser.add_argument("--version", action="version", version="1.0.0")
    return parser.parse_args(args)


def calculate_phage_to_host(sylph_tax, sample_id):
    phage_host_ratio_lst = []

    # filter to virus rows
    virus_df = (
        pl.read_csv(sylph_tax, separator='\t', skip_rows=1, null_values=['NA'], new_columns=['clade_name', 'taxonomic_abundance', 'sequence_abundance', 'ani', 'coverage', 'virus_host'])
            .filter(pl.col('virus_host').is_not_null())
            .with_columns([
                pl.col('virus_host').str.replace_all(';', '|'),
                pl.lit(sample_id).alias('sample_id'),
                pl.col('clade_name').str.replace(r'.*vSPECIES-', '').str.replace(r'\|.*', '').cast(pl.Int64).alias('species_cluster_id'),
            ])
    )

    # filter to bacterial rows
    bac_df = (
        pl.read_csv(sylph_tax, separator='\t', skip_rows=1, null_values=['NA'], new_columns=['clade_name', 'taxonomic_abundance', 'sequence_abundance', 'ani', 'coverage', 'virus_host'])
            .filter(pl.col('clade_name').str.starts_with('d__Bacteria'))
    )

    # join at phage:host at level
    species_match = (
        virus_df
            .join(bac_df, left_on='virus_host', right_on='clade_name', how='inner')
            .with_columns([
                (pl.col('taxonomic_abundance') / pl.col('taxonomic_abundance_right')).alias('phage_host_ratio'),
                pl.col('clade_name').str.split('t__').list[1].alias('votu_rep'),
            ])
    )
    phage_host_ratio_lst.append(species_match)

    # join phage:host at genus level for viruses that did not match at species level
    genus_match = (
        virus_df
            .with_columns([pl.col('virus_host').str.split('|s__').list[0]])
            .filter(~pl.col('species_cluster_id').is_in(set(species_match['species_cluster_id'])))
            .join(bac_df, left_on='virus_host', right_on='clade_name', how='inner')
            .with_columns([
                (pl.col('taxonomic_abundance') / pl.col('taxonomic_abundance_right')).alias('phage_host_ratio'),
                pl.col('clade_name').str.split('t__').list[1].alias('votu_rep'),
            ])
    )
    phage_host_ratio_lst.append(genus_match)

    # combine all phage:host ratios
    phage_host_ratio_df = pl.concat(phage_host_ratio_lst)[['species_cluster_id', 'phage_host_ratio', 'virus_host']]

    return phage_host_ratio_df


def join_mvirs_then_filter_overlap(df, mvirs_df):
    """Left-join mVIRs on contig like before, then keep num_oprs / num_clipped only when the
    provirus interval in ``query`` (``|provirus_<start>_<end>``) overlaps mVIRs ``start``–``end``.
    Collapses duplicate rows from the join so the frame has the same length as ``df``."""
    df = df.with_row_index('_mvirs_row_id')
    if mvirs_df.height == 0:
        return (
            df.with_columns([
                pl.lit(None).cast(pl.Int64).alias('num_oprs'),
                pl.lit(None).cast(pl.Int64).alias('num_clipped'),
            ])
            .drop('_mvirs_row_id')
        )

    if 'start' in mvirs_df.columns and 'end' in mvirs_df.columns:
        mvirs_side = mvirs_df.select([
            'contig_id_no_prophage',
            pl.col('start').cast(pl.Int64).alias('mvirs_start'),
            pl.col('end').cast(pl.Int64).alias('mvirs_end'),
            'num_oprs',
            'num_clipped',
        ])
    else:
        mvirs_side = mvirs_df.select(['contig_id_no_prophage', 'num_oprs', 'num_clipped'])

    joined = df.join(mvirs_side, on='contig_id_no_prophage', how='left')

    if 'mvirs_start' in joined.columns:
        joined = joined.with_columns([
            pl.col('reference').str.extract(r'\|provirus_(\d+)_(\d+)', 1).cast(pl.Int64).alias('phage_start'),
            pl.col('reference').str.extract(r'\|provirus_(\d+)_(\d+)', 2).cast(pl.Int64).alias('phage_end'),
        ])
        overlap = (
            pl.col('phage_start').is_not_null()
            & pl.col('phage_end').is_not_null()
            & pl.col('mvirs_start').is_not_null()
            & pl.col('mvirs_end').is_not_null()
            & (pl.col('phage_start') <= pl.col('mvirs_end'))
            & (pl.col('phage_end') >= pl.col('mvirs_start'))
        )
        joined = joined.with_columns([
            pl.when(overlap).then(pl.col('num_oprs')).otherwise(None).alias('num_oprs_use'),
            pl.when(overlap).then(pl.col('num_clipped')).otherwise(None).alias('num_clipped_use'),
        ])
    else:
        joined = joined.with_columns([
            pl.col('num_oprs').alias('num_oprs_use'),
            pl.col('num_clipped').alias('num_clipped_use'),
        ])

    exclude = {
        '_mvirs_row_id',
        'mvirs_start',
        'mvirs_end',
        'phage_start',
        'phage_end',
        'num_oprs',
        'num_clipped',
        'num_oprs_use',
        'num_clipped_use',
    }
    agg_exprs = [
        pl.col(c).first()
        for c in joined.columns
        if c not in exclude
    ]
    agg_exprs.extend([
        pl.col('num_oprs_use').max().alias('num_oprs'),
        pl.col('num_clipped_use').max().alias('num_clipped'),
    ])

    return joined.group_by('_mvirs_row_id', maintain_order=True).agg(agg_exprs).drop('_mvirs_row_id')


def create_activity_input(coverm_df, genome_to_species_df, uhvdb_metadata_df, phage_host_ratio_df, sylph_tax_df, new2all_df, classify_df, propagate_df, mvirs_df):
    # aggregate to species level
    cf_metag_data_species = (
        coverm_df
            # filter to breadth ratio >= 0.6
            .filter(pl.col('breadth_ratio') >= 0.6)
            # join with genome to species mapping
            .join(genome_to_species_df, left_on='contig_id', right_on='uhvdb_id', how='left')
            # join with uhvdb metadata
            .join(uhvdb_metadata_df, on='species_cluster_id', how='left')
            # filter metadata to one sequence per hash
            .filter(pl.col('seq_name') == pl.col('seqhash_rep'))
            # filter metadata to sequences that are in the coverm contigs
            .filter(pl.col('contig_id') == pl.col('genomovar_rep'))
            # join with assembly-specific metrics
            .join(new2all_df[['query', 'gani', 'reference']], left_on='contig_id', right_on=['query'], how='left')
            .join(classify_df, left_on='reference', right_on='seq_name', how='left')
            .join(propagate_df, left_on=['reference'], right_on=['prophage'], how='left')
            .with_columns([
                pl.col('reference').str.split('|provirus').list[0].alias('contig_id_no_prophage')
            ])
            .pipe(join_mvirs_then_filter_overlap, mvirs_df)
            .filter(pl.col('reference').is_not_null())
            # group by species cluster id, sample id, and group
            .group_by(['species_cluster_id', 'sample_id', 'group'])
            .agg([
                # count species members by checkv quality
                (pl.col('checkv_quality') == 'Complete').sum().alias('complete_count'),
                (pl.col('checkv_quality') == 'High-quality').sum().alias('high_quality_count'),
                # add assembly-specific metrics
                (pl.col('gani')).median().alias('assem_med_ani'),
                (pl.col('circular_count')).median().alias('assem_complete_count'),
                (pl.col('max_n_hallmarks')).median().alias('assem_med_n_hallmarks'),
                (pl.col('max_contig_length')).median().alias('assem_med_contig_length'),
                (pl.col('max_viral_genes')).median().alias('assem_med_viral_genes'),
                (pl.col('max_host_genes')).median().alias('assem_med_host_genes'),
                (pl.col('CohenD')).median().alias('assem_med_cohend'),
                (pl.col('prophage-host_ratio')).median().alias('assem_med_prophage_host'),
                (pl.col('num_oprs').median()).alias('assem_med_num_oprs'),
                (pl.col('num_clipped').median()).alias('assem_med_num_clipped'),
                # median number of geNomad virus hallmarks
                (pl.col('n_hallmarks')).median().alias('med_n_hallmarks'),
                # median ANI * AF for CheckV 
                ((pl.col('aai_id')/100) * pl.col('aai_af')).median().alias('med_aai_id_af'),
                # median viral and host genes CheckV
                (pl.col('viral_genes')).median().alias('med_viral_genes'),
                (pl.col('host_genes')).median().alias('med_host_genes'),
                # median BACPHLIP virulent score
                (pl.col('virulent').median()).alias('med_virulent_score'),
                # median number of integration related genes
                ((pl.col('phrog_integration_excision')).median() + (pl.col('empathi_integration')).median()).alias('med_integration_related'),
                # median number of genes per genome
                (pl.col('num_capsid').median()).alias('med_num_capsid'),
                (pl.col('num_tail').median()).alias('med_num_tail'),
                (pl.col('num_lysis').median()).alias('med_num_lysis'),
                (pl.col('mcp_hallmark').median()).alias('med_mcp_hallmark'),
                (pl.col('terl_hallmark').median()).alias('med_terL_hallmark'),
                (pl.col('portal_hallmark').median()).alias('med_portal_hallmark'),
                # read alignment metrics
                (pl.col('breadth').median()).alias('breadth'),
                (pl.col('breadth_ratio').median()).alias('breadth_ratio'),
                (pl.col('variance').median()).alias('variance'),
                (pl.col('trimmed_mean').median()).alias('trimmed_mean'),
            ])
            .with_columns([
                (pl.col('variance')/pl.col('trimmed_mean')).alias('variance_ratio'),
            ])
            .join(phage_host_ratio_df, on=['species_cluster_id'], how='left')
            .join(sylph_tax_df.select(['species_cluster_id', 'ani']), on=['species_cluster_id'], how='left')
            .unique(['species_cluster_id', 'sample_id'])
            .fill_null(0.00)
    )

    return cf_metag_data_species


def calculate_activity(activity_input_df, model_path, metadata_path):

    # =============================================================================
    # 1. LOAD MODEL AND METADATA
    # =============================================================================
    pipeline = joblib.load(model_path)
    metadata = joblib.load(metadata_path)

    # Extract info from metadata
    required_features = metadata["numeric_cols"]
    t90 = metadata["thresh_90"]
    t75 = metadata["thresh_75"]
    t50 = metadata["thresh_50"]

    # =============================================================================
    # 2. LOAD AND PREPROCESS NEW DATA
    # =============================================================================
    processed_results = activity_input_df

    # =============================================================================
    # 3. GENERATE PREDICTIONS
    # =============================================================================
    # Scikit-learn expects the exact columns in the exact order as training
    X_new = processed_results.select(required_features).to_pandas()
    X_new = X_new.replace([np.inf, -np.inf], np.nan)

    # Get probability of "Active" (Class 1)
    probs = pipeline.predict_proba(X_new)[:, 1]

    # =============================================================================
    # 4. CATEGORIZE BY CONFIDENCE TIERS
    # =============================================================================
    final_df = (
        processed_results
            .with_columns([
                pl.Series("activity_probability", probs)
            ])
            .with_columns([
                pl.when(pl.col("activity_probability") >= t90).then(pl.lit("High"))
                    .when(pl.col("activity_probability") >= t75).then(pl.lit("Medium"))
                    .when(pl.col("activity_probability") >= t50).then(pl.lit("Low"))
                    .otherwise(pl.lit("No Prediction"))
                    .alias("confidence_tier")
            ])
    )

    return final_df


def main(args=None):
    args = parse_args(args)

    # load inputs
    uhvdb_metadata_df = pl.read_csv(args.uhvdb_metadata, separator='\t')
    genome_to_species_df = uhvdb_metadata_df.select(['uhvdb_id', 'species_cluster_id']).unique()
    coverm_df = (
        pl.read_csv(args.coverm, separator='\t', new_columns=['contig_id', 'trimmed_mean', 'mean', 'variance', 'covered_bases', 'length'])
            .with_columns([
                    (pl.col('covered_bases')/pl.col('length')).alias('breadth'),
                    pl.lit(args.sample_id).alias('sample_id'),
                    pl.lit(args.group).alias('group'),
                ])
                .with_columns([
                    (1 - math.e**(-0.833 * pl.col('mean'))).alias('expected_breadth'),
                ])
                .with_columns([
                    (pl.col('breadth')/pl.col('expected_breadth')).alias('breadth_ratio'),
                ])
    )
    sylph_tax_df = (
        pl.read_csv(args.sylph_tax, separator='\t', skip_rows=1, null_values=['NA'], new_columns=['clade_name', 'taxonomic_abundance', 'sequence_abundance', 'ani', 'coverage', 'virus_host'])
            .filter(pl.col('clade_name').str.starts_with('Viruses'))
            .filter(pl.col('clade_name').str.contains('t__'))
            .with_columns([
                pl.col('clade_name').str.replace(r'.*vSPECIES-', '').str.replace(r'\|.*', '').cast(pl.Int64).alias('species_cluster_id'),
            ])
    )
    try:
        propagate_df = (
            pl.read_csv(args.propagate, separator='\t', null_values=['NA'], columns=['prophage', 'prophage_len', 'host', 'CohenD', 'host_len', 'prophage-host_ratio'])
                .with_columns([
                    pl.col('prophage').cast(pl.String),
                    pl.col('host').cast(pl.String),
                    pl.col('prophage_len').cast(pl.Int64),
                    pl.col('CohenD').cast(pl.Float64),
                    pl.col('prophage-host_ratio').cast(pl.Float64),
                    pl.col('prophage').str.split('_k').list[0].alias('sample_id')
                ])
        )
    except:
        propagate_df = pl.DataFrame(
            schema={
                "prophage": pl.Utf8,
                "prophage_len": pl.Int64,
                "host": pl.Utf8,
                "CohenD": pl.Float64,
                "prophage-host_ratio": pl.Float64,
                "sample_id": pl.Utf8,
            }
        )
    try:
        mvirs_df = (
            pl.read_csv(args.mvirs, separator=' ', has_header=False, new_columns=['mvirs_id'])
                .with_columns([
                    pl.col('mvirs_id').str.replace('>', '').str.split(':').list[0].alias('contig_id_no_prophage'),
                    pl.col('mvirs_id').str.replace('>', '').str.split(':').list[1].str.split('-').list[0].alias('start'),
                    pl.col('mvirs_id').str.replace('>', '').str.split(':').list[1].str.split('-').list[1].str.replace(r'\s.*', '').alias('end'),
                    pl.col('mvirs_id').str.split('OPRs=').list[1].str.split('-').list[0].cast(pl.Int64).alias('num_oprs'),
                    pl.col('mvirs_id').str.split('HSs=').list[1].str.split('-').list[0].cast(pl.Int64).alias('num_clipped'),
                ])
        )
    except:
        mvirs_df = pl.DataFrame(
            schema={
                "contig_id_no_prophage": pl.Utf8,
                "start": pl.Int64,
                "end": pl.Int64,
                "num_oprs": pl.Int64,
                "num_clipped": pl.Int64,
            }
        )

    classify_df = (
        pl.read_csv(args.classify, separator='\t', null_values=['NA'], columns=['seq_name', 'topology', 'completeness', 'completeness_method', 'n_hallmarks', 'viral_genes', 'host_genes', 'contig_length', 'proviral_length'])
            .with_columns([
                pl.when(pl.col('contig_length').is_not_null()).then(pl.col('contig_length')).otherwise(pl.col('proviral_length')).alias('contig_length')
            ])
            .group_by('seq_name')
            .agg([
                ((pl.col('topology').str.contains('TR')) | (pl.col('completeness_method').str.contains('TR'))).sum().alias('circular_count'),
                (pl.col('completeness').max()).alias('max_completeness'),
                (pl.col('n_hallmarks').max()).alias('max_n_hallmarks'),
                (pl.col('viral_genes').max()).alias('max_viral_genes'),
                (pl.col('host_genes').max()).alias('max_host_genes'),
                (pl.col('contig_length').max()).alias('max_contig_length'),
            ])
    )
    new2all_df = (
        pl.read_csv(args.new2all, separator='\t', null_values=['NA'], columns=['query', 'reference', 'gani'])
            .filter(pl.col('query').is_in(set(coverm_df.filter(pl.col('breadth_ratio') >= 0.6)['contig_id'])))
            .filter(pl.col('reference').is_in(set(classify_df['seq_name'])))
            # keep only the best query for each reference
            .sort('gani', descending=True)
            .unique('reference', maintain_order=True)
    )
    reference_activity_df = (
        pl.read_csv(args.reference_activity, separator='\t', null_values=['NA'], columns=['species_cluster_id', 'activity_probability', 'confidence_tier'])
            .rename({
                'activity_probability': 'reference_activity_probability',
                'confidence_tier': 'reference_confidence_tier',
            })
    )

    # calculate phage:host ratio
    phage_host_ratio_df = calculate_phage_to_host(args.sylph_tax, args.sample_id)

    # create activity input
    activity_input_df = create_activity_input(coverm_df, genome_to_species_df, uhvdb_metadata_df, phage_host_ratio_df, sylph_tax_df, new2all_df, classify_df, propagate_df, mvirs_df)

    # calculate activity
    activity_df = calculate_activity(activity_input_df, args.model_path, args.metadata_path)

    # combine activity with all other metadata
    activity_w_metadata_df = (
        coverm_df
            .filter(pl.col('breadth_ratio') >= 0.6)
            .join(genome_to_species_df, left_on='contig_id', right_on='uhvdb_id', how='left')
            .join(uhvdb_metadata_df, on='species_cluster_id', how='left')
            .filter(pl.col('seq_name') == pl.col('seqhash_rep'))
            .filter(pl.col('contig_id') == pl.col('genomovar_rep'))
            .join(new2all_df[['query', 'gani', 'reference']], left_on=['contig_id'], right_on=['query'], how='left')
            .join(classify_df, left_on='reference', right_on='seq_name', how='left')
            .join(propagate_df, left_on=['reference'], right_on=['prophage'], how='left')
            .with_columns([
                pl.col('reference').str.split('|provirus').list[0].alias('contig_id_no_prophage')
            ])
            .pipe(join_mvirs_then_filter_overlap, mvirs_df)
            .with_columns([
                pl.col('ictv_class').fill_null('Unclassified'),
                pl.col('ictv_family').fill_null('Unclassified'),
                pl.col('host_lineage').fill_null('Unclassified'),
            ])
            .group_by(['species_cluster_id', 'sample_id', 'group'])
            .agg([
                # count species members by checkv quality
                (pl.col('checkv_quality') == 'Complete').sum().alias('complete_count'),
                (pl.col('checkv_quality') == 'High-quality').sum().alias('high_quality_count'),
                # add assembly-specific metrics
                (pl.col('circular_count')).median().alias('assem_complete_count'),
                (pl.col('CohenD')).median().alias('assem_med_cohend'),
                (pl.col('prophage-host_ratio')).median().alias('assem_med_prophage_host'),
                (pl.col('num_oprs').median()).alias('assem_med_num_oprs'),
                (pl.col('num_clipped').median()).alias('assem_med_num_clipped'),
                # identify most common ictv class
                pl.col('ictv_class').mode().alias('most_common_ictv_class'),
                pl.col('ictv_family').mode().alias('most_common_ictv_family'),
                # identify most common uhvdb clusters
                pl.col('family_cluster_id').mode().alias('most_common_family_cluster_id'),
                pl.col('genus_cluster_id').mode().alias('most_common_genus_cluster_id'),
                # get the most common host taxonomy
                pl.col('host_lineage').mode().alias('most_common_host_taxonomy'),
                # get lifestyle information for detected viruses
                (pl.col('temperate').median()).alias('med_temperate_score'),
                pl.len().alias('num_genomovars_in_species'),
                ((pl.col('phrog_integration_excision') > 0) | (pl.col('empathi_integration') > 0)).sum().alias('count_integration_related'),
                ((pl.col('integration_status') == 'integrated').sum()).alias('count_integrated'),
                ((pl.col('checkv_quality') == 'Complete').sum()).alias('count_complete'),
                # get functional information
                pl.col('num_proteins').median().alias('med_protein_count'),
                (pl.col('num_uniprot_ips').median() / pl.col('num_proteins').median()).alias('mean_proportion_uniprot_ips'),
                (pl.col('num_capsid').median()).alias('med_num_capsid'),
                (pl.col('num_tail').median()).alias('med_num_tail'),
                (pl.col('num_lysis').median()).alias('med_num_lysis'),
                (pl.col('mcp_hallmark').median()).alias('med_mcp_hallmark'),
                (pl.col('terl_hallmark').median()).alias('med_terL_hallmark'),
                (pl.col('portal_hallmark').median()).alias('med_portal_hallmark'),
                ((pl.col('num_card') > 0 ).sum()).alias('count_card'),
                ((pl.col('num_vfdb') > 0 ).sum()).alias('count_vfdb'),
                # get genome information
                (pl.col('length').median()).alias('genome_length'),
                (pl.col('breadth').median()).alias('breadth'),
                (pl.col('breadth_ratio').median()).alias('breadth_ratio'),
                (pl.col('variance').median()).alias('variance'),
                (pl.col('trimmed_mean').median()).alias('trimmed_mean'),
            ])
            .with_columns([
                (pl.col('variance')/pl.col('trimmed_mean')).alias('variance_ratio'),
            ])
            .with_columns([
                pl.col('most_common_ictv_class').list[0],
                pl.col('most_common_ictv_family').list[0],
                pl.col('most_common_family_cluster_id').list[0],
                pl.col('most_common_genus_cluster_id').list[0],
                pl.col('most_common_host_taxonomy').list[0],
            ])
            .join(phage_host_ratio_df, on=['species_cluster_id'], how='left')
            .join(sylph_tax_df.select(['species_cluster_id', 'taxonomic_abundance', 'ani']), on=['species_cluster_id'], how='left')
            .join(reference_activity_df, on=['species_cluster_id'], how='left')
            .join(activity_df[['species_cluster_id', 'activity_probability', 'confidence_tier']].with_columns([pl.col('species_cluster_id').cast(pl.Int64)]), on=['species_cluster_id'], how='left')
            .rename({
                'activity_probability': 'assembly_activity_probability',
                'confidence_tier': 'assembly_confidence_tier',
            })
            .with_columns([
                pl.when(pl.col('assembly_confidence_tier').is_not_null()).then(pl.col('assembly_confidence_tier'))
                    .otherwise(pl.col('reference_confidence_tier')).alias('hybrid_activity_tier')
            ])
    )

    # write activity to tsv
    activity_w_metadata_df.write_csv(args.output, separator='\t')


if __name__ == "__main__":
    sys.exit(main())
