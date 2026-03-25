/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// FUNCTIONS
def rmEmptyTsvs(ch_tsvs) {
    def ch_nonempty_tsvs = ch_tsvs
        .filter { _meta, tsv ->
            try {
                file(tsv).countLines( limit: 2 ) > 1
            } catch (java.util.zip.ZipException _e) {
                log.debug "[rmEmptyTsvss]: ${tsv} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (_EOFException) {
                log.debug "[rmEmptyTsvss]: ${tsv} has an EOFException, this is likely an empty gzipped file."
            }
        }
    return ch_nonempty_tsvs
}

// MODULES
include { DIAMOND_BLASTP as DIAMOND_NEWBLASTP   } from '../../../modules/local/diamond/blastp'
include { DIAMOND_BLASTP2 as DIAMOND_OLDBLASTP  } from '../../../modules/local/diamond/blastp2'
include { DIAMOND_BLASTPSELF            } from '../../../modules/local/diamond/blastpself'
include { DIAMOND_MAKEDB as DIAMOND_MAKENEWDB   } from '../../../modules/local/diamond/makedb'
include { DIAMOND_MAKEDB as DIAMOND_MAKEOLDDB   } from '../../../modules/local/diamond/makedb'
include { MCL                           } from '../../../modules/local/mcl'
include { PROTEINSIMILARITY_SELFSCORE   } from '../../../modules/local/proteinsimilarity/selfscore'
include { PROTEINSIMILARITY_NORMSCORE   } from '../../../modules/local/proteinsimilarity/normscore'
include { SEQKIT_SPLIT2                 } from '../../../modules/local/seqkit/split2'
include { UHVDB_CATNOHEADER             } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_AAICLUSTER              } from '../../../modules/local/uhvdb/aaicluster'
include { UHVDB_REPGRAPH                } from '../../../modules/local/uhvdb/repsgraph'


// SUBWORKFLOWS
include { MCLCLUSTER as MCLCLUSTER_SUBFAMILY    } from '../../../subworkflows/local/mclcluster'
include { MCLCLUSTER as MCLCLUSTER_GENUS        } from '../../../subworkflows/local/mclcluster'
include { MCLCLUSTER as MCLCLUSTER_SUBGENUS     } from '../../../subworkflows/local/mclcluster'

workflow AAICLUSTER {

    take:
    new_species_reps_fna_gz
    old_species_reps_fna_gz

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def normscore_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/hq_hc_species_proteinsimilarity.tsv.gz"
    def clusters_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/hq_hc_species_aai_clusters.tsv.gz"

    if ( file(normscore_tsv_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping AAICLUSTER workflow."
    
        ch_normscore_tsv_gz    = channel.fromPath(normscore_tsv_gz_path).map { tsv_gz -> [ [ id:"hq_hc_species_proteinsimilarity" ], tsv_gz ] }
        ch_clusters_tsv_gz    = channel.fromPath(clusters_tsv_gz_path).map { tsv_gz -> [ [ id:"hq_hc_species_aai_clusters" ], tsv_gz ] }
    } else {

        //
        // MODULE: Split virus genomes into smaller chunks for more efficient mapping
        //
        SEQKIT_SPLIT2(
            new_species_reps_fna_gz,
            params.aaicluster_split_size
        )
        ch_split_viruses_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_gz ->
                [ [ id: fna_gz.getBaseName().replace(".fna", "") ], fna_gz ]
            }

        //
        // MODULE: Make a DIAMOND database from new species representatives
        //
        DIAMOND_MAKENEWDB(
            new_species_reps_fna_gz
        )

        //
        // MODULE: Make a DIAMOND database from old species representatives
        //
        DIAMOND_MAKEOLDDB(
            old_species_reps_fna_gz
        )

        //
        // MODULE: Align new reps to each other
        //
        ch_diamond_blastp_input = ch_split_viruses_fna_gz
            .combine(DIAMOND_MAKENEWDB.out.dmnd.map { _meta, dmnd -> [ dmnd ] })
        DIAMOND_NEWBLASTP(
            ch_diamond_blastp_input
        )

        //
        // MODULE: Align new reps to old reps
        //
        ch_diamond_blastp_input = DIAMOND_NEWBLASTP.out.faa_gz.map { meta, dmnd -> [ [ id: meta.id + "_old" ], dmnd ] }
            .combine(DIAMOND_MAKEOLDDB.out.dmnd.map { _meta, dmnd -> [ dmnd ] })
        DIAMOND_OLDBLASTP(
            ch_diamond_blastp_input
        )

        //
        // MODULE: Align new reps to self
        //
        DIAMOND_BLASTPSELF(
            DIAMOND_NEWBLASTP.out.faa_gz
        )

        //
        // MODULE: Calculate self score
        //
        PROTEINSIMILARITY_SELFSCORE(
            DIAMOND_BLASTPSELF.out.tsv_gz
        )

        //
        // MODULE: Calculate normalized similarity score
        //
        ch_normscore_input = PROTEINSIMILARITY_SELFSCORE.out.tsv_gz
            .combine(DIAMOND_NEWBLASTP.out.tsv_gz, by:0)
            .mix(
                PROTEINSIMILARITY_SELFSCORE.out.tsv_gz
                    .combine(DIAMOND_OLDBLASTP.out.tsv_gz.map { meta, tsv_gz -> [ [ id: meta.id.toString().replace("_old", "") ], tsv_gz ] }, by:0)
                    .map { meta, selfscore_tsv_gz, blastp_tsv_gz -> [ [ id: meta.id + "_old" ], selfscore_tsv_gz, blastp_tsv_gz ] }
            )

        PROTEINSIMILARITY_NORMSCORE(
            ch_normscore_input
        )

        //
        // MODULE: Combine normalized similarity scores across all chunks
        //
        ch_uhvdb_new_rep_graph = channel.empty()
        if ( file("${params.uhvdb_dir}/uhvdb_aaicluster_gani.tsv.gz").exists() ) {
            ch_uhvdb_gani_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_aaicluster_gani.tsv.gz")

            //
            // MODULE: Filter graph to contain only new reps
            //
            UHVDB_REPGRAPH(
                new_species_reps_fna_gz.combine(old_species_reps_fna_gz.map { _meta, fna_gz -> [ fna_gz ] }),
                ch_uhvdb_gani_tsv_gz
            )
            ch_uhvdb_new_rep_graph = UHVDB_REPGRAPH.out.gani_gz.map { tsv_gz -> [ [ id:'uhvdb_new_rep_graph' ], tsv_gz ] }
        }

        ch_catnoheader_input = PROTEINSIMILARITY_NORMSCORE.out.tsv_gz
            .mix(ch_uhvdb_new_rep_graph)
            .map { _meta, tsv_gz -> [ tsv_gz ] }
            .collect()
            .map { tsv_gz -> [ [ id:'hq_hc_species_proteinsimilarity' ], tsv_gz, 'tsv.gz' ] }
        UHVDB_CATNOHEADER(
            ch_catnoheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/"
        )
        ch_mcl_input = UHVDB_CATNOHEADER.out.combined.map { _meta, tsv_gz -> [ [ id:'family' ], tsv_gz ] }


        //
        // MODULE: Cluster all reps using MCL
        //
        MCL(
            ch_mcl_input
        )

        //
        // SUBWORKFLOW: CLUSTER MCL output into subfamily clusters
        //
        ch_mcl_subfamily_input = rmEmptyTsvs(UHVDB_CATNOHEADER.out.combined).map { _meta, tsv_gz -> [ [ id: 'subfamily' ], tsv_gz ] }
            .combine(MCL.out.mcl_gz.map { _meta, mcl_gz -> [ mcl_gz ] })
        MCLCLUSTER_SUBFAMILY(
            ch_mcl_subfamily_input,
            32.0
        )

        //
        // SUBWORKFLOW: CLUSTER MCL output into genus clusters
        //
        ch_mcl_genus_input = rmEmptyTsvs(MCLCLUSTER_SUBFAMILY.out.tsv_gz).map { _meta, tsv_gz -> [ [ id: 'genus' ], tsv_gz ] }
            .combine(MCLCLUSTER_SUBFAMILY.out.mcl_gz.map { _meta, mcl_gz -> [ mcl_gz ] })
        MCLCLUSTER_GENUS(
            ch_mcl_genus_input,
            65.0
        )

        //
        // SUBWORKFLOW: CLUSTER MCL output into subgenus clusters
        //
        ch_mcl_subgenus_input = rmEmptyTsvs(MCLCLUSTER_GENUS.out.tsv_gz).map { _meta, tsv_gz -> [ [ id: 'subgenus' ], tsv_gz ] }
            .combine(MCLCLUSTER_GENUS.out.mcl_gz.map { _meta, mcl_gz -> [ mcl_gz ] })
        MCLCLUSTER_SUBGENUS(
            ch_mcl_subgenus_input,
            80.0
        )

        ch_subfamily_mcl_gz = MCLCLUSTER_SUBFAMILY.out.mcl_gz
            .ifEmpty { [ [ id: 'subfamily' ], [] ] }

        ch_genus_mcl_gz = MCLCLUSTER_GENUS.out.mcl_gz
            .ifEmpty { [ [ id: 'genus' ], [] ] }

        ch_subgenus_mcl_gz = MCLCLUSTER_SUBGENUS.out.mcl_gz
            .ifEmpty { [ [ id: 'subgenus' ], [] ] }

        //
        // MODULE: Create a cluster file for AAI clusters
        //
        UHVDB_AAICLUSTER(
            new_species_reps_fna_gz.map { _meta, fna_gz -> [ [ id:'hq_hc_species_aai_clusters' ], fna_gz ] },
            old_species_reps_fna_gz,
            MCL.out.mcl_gz,
            ch_subfamily_mcl_gz,
            ch_genus_mcl_gz,
            ch_subgenus_mcl_gz,
            "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/"
        )

        ch_normscore_tsv_gz = UHVDB_CATNOHEADER.out.combined
        ch_clusters_tsv_gz = UHVDB_AAICLUSTER.out.tsv_gz
    }

    emit:
    normscore_tsv_gz    = ch_normscore_tsv_gz
    clusters_tsv_gz     = ch_clusters_tsv_gz
}
