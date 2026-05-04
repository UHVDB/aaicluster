/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// FUNCTIONS
def rmEmptyTsvs(ch_tsvs) {
    def ch_nonempty_tsvs = ch_tsvs
        .filter { tsv ->
            try {
                file(tsv).countLines( limit: 2 ) > 0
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
include { MCL                           } from '../../../modules/local/mcl'
include { UHVDB_ANIREPS                 } from '../../../modules/local/uhvdb/anireps'
include { UHVDB_CATNOHEADER             } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_REPGRAPH                } from '../../../modules/local/uhvdb/repsgraph'
include { UHVDB_REPGRAPH as UHVDB_REPGRAPH2 } from '../../../modules/local/uhvdb/repsgraph'
include { VCLUST_NEW2ALL                } from '../../../modules/local/vclust/new2all'
include { VCLUST_NEW2NEW                } from '../../../modules/local/vclust/new2new'

workflow ANICLUSTER {

    take:
    new_fna_gz
    old_fna_gz
    virus_tsv_gz
    completeness_tsv_gz
    cluster_level

    main:

    if ( "${cluster_level}" == "genomovars" ) {
        min_ani = 0.995
        min_af = 1.0
        reps = "unique"
    } else if ( "${cluster_level}" == "species" ) {
        min_ani = 0.95
        min_af = 0.85
        reps = "genomovars"
    }

    if ( file("${params.uhvdb_dir}/uhvdb_${cluster_level}_gani.tsv.gz").exists() ) {
        ch_uhvdb_graph = channel.fromPath("${params.uhvdb_dir}/uhvdb_${cluster_level}_gani.tsv.gz")
        ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz")
        ch_uhvdb_reps_fna_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_unique_reps.fna.gz")
    } else {
        ch_uhvdb_graph = channel.of([])
        ch_uhvdb_metadata_tsv_gz = channel.of([])
        ch_uhvdb_reps_fna_gz = channel.of([])
    }


    ch_rep_graph_gani_tsv_gz = channel.empty()
    if ( file("${params.uhvdb_dir}/uhvdb_${cluster_level}_gani.tsv.gz").exists() ) {
        //
        // MODULE: Align new reps to old reps
        //
        VCLUST_NEW2ALL(
            new_fna_gz.combine(old_fna_gz),
            min_ani,
            min_af
        )

        //
        // MODULE: Filter old graph to contain only new reps
        //
        UHVDB_REPGRAPH(
            rmEmptyTsvs(ch_uhvdb_graph.map { gani_gz -> [ [ id: 'uhvdb_gani_gz' ], gani_gz ] }),
            new_fna_gz.combine(old_fna_gz).map { _meta, new_fna_file, old_fna_file -> [ [ id:'old_hq_hc_genomovars' ], new_fna_file, old_fna_file ] }
        )
        ch_rep_graph_gani_tsv_gz = UHVDB_REPGRAPH.out.gani_gz

        //
        // MODULE: Filter new2all graph to contain only new reps
        //
        UHVDB_REPGRAPH2(
            rmEmptyTsvs(VCLUST_NEW2ALL.out.gani_gz),
            new_fna_gz.combine(old_fna_gz)
            
        )
        ch_rep_graph_gani_tsv_gz = ch_rep_graph_gani_tsv_gz.mix(UHVDB_REPGRAPH2.out.gani_gz)
    }

    //
    // MODULE: Align new reps to each other
    //
    VCLUST_NEW2NEW(
        new_fna_gz,
        min_ani,
        min_af
    )

    //
    // MODULE: Cluster all reps using MCL
    //
    if ( file("${params.uhvdb_dir}/uhvdb_${cluster_level}_gani.tsv.gz").exists() ) {
        ch_mcl_input = VCLUST_NEW2NEW.out.gani_gz.map { _meta, gani_gz -> gani_gz }
            .mix( ch_rep_graph_gani_tsv_gz )
            .collect()
            .map { gani_gzs -> [ [ id: cluster_level], gani_gzs ] }
    } else {
        ch_mcl_input = VCLUST_NEW2NEW.out.gani_gz
    }

    UHVDB_CATNOHEADER(
        ch_mcl_input.map { _meta, tsv_gz -> tsv_gz }.collect() .map { tsv_gz -> [ [ id: "uhvdb_" + cluster_level + "_gani" ], tsv_gz, 'tsv.gz' ] },
        "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/"
    )

    MCL(
        UHVDB_CATNOHEADER.out.combined.map { _meta, gani_gz -> [ [ id: cluster_level ], gani_gz ] }
    )

    //
    // MODULE: Extract cluster representatives and cluster information
    //  
    if ( file("${params.uhvdb_dir}/uhvdb_${cluster_level}_gani.tsv.gz").exists() ) {
        UHVDB_ANIREPS(
            new_fna_gz.map { _meta, fna_gz -> [ [ id:'hq_hc_' + cluster_level ], fna_gz ] },
            old_fna_gz,
            ch_uhvdb_reps_fna_gz,
            virus_tsv_gz,
            completeness_tsv_gz,
            MCL.out.mcl_gz,
            ch_uhvdb_metadata_tsv_gz,
            "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/",
            "${cluster_level}"
        )
        ch_old_reps_fna_gz = UHVDB_ANIREPS.out.old_fna_gz
    } else {
        UHVDB_ANIREPS(
            new_fna_gz.map { _meta, fna_gz -> [ [ id:'hq_hc_' + cluster_level ], fna_gz ] },
            old_fna_gz,
            ch_uhvdb_reps_fna_gz,
            virus_tsv_gz,
            completeness_tsv_gz,
            MCL.out.mcl_gz,
            ch_uhvdb_metadata_tsv_gz,
            "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/",
            "${cluster_level}"
        )
        ch_old_reps_fna_gz = channel.of([[id:'hq_hc_' + cluster_level], file('NO_FILE')])
    }

    ch_ani_gani_tsv_gz = UHVDB_CATNOHEADER.out.combined
    ch_cluster_info_tsv_gz = UHVDB_ANIREPS.out.tsv_gz
    ch_new_reps_fna_gz = UHVDB_ANIREPS.out.new_fna_gz
    

    emit:
    gani_tsv_gz         = ch_ani_gani_tsv_gz
    cluster_info_tsv_gz = ch_cluster_info_tsv_gz
    new_reps_fna_gz     = ch_new_reps_fna_gz
    old_reps_fna_gz     = ch_old_reps_fna_gz
}
