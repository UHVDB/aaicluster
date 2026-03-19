/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// MODULES
include { MCL                           } from '../../../modules/local/mcl'
include { UHVDB_ANIREPS                 } from '../../../modules/local/uhvdb/anireps'
include { UHVDB_CATNOHEADER             } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_REPGRAPH                } from '../../../modules/local/uhvdb/repsgraph'
include { VCLUST_NEW2ALL                } from '../../../modules/local/vclust/new2all'
include { VCLUST_NEW2NEW                } from '../../../modules/local/vclust/new2new'

workflow ANICLUSTER {

    take:
    new_reps_fna_gz        // channel: [ [ meta ], virus.fna.gz ]
    old_reps_fna_gz        // channel: [ [ meta ], virus.fna.gz ]
    virus_tsv_gz        // channel: [ [ meta ], virus.tsv.gz ]
    completeness_tsv_gz // channel: [ [ meta ], virus_completeness.tsv.gz ]
    cluster_level       // channel: [ cluster_level ]

    main:

    if ( "${cluster_level}" == "genomovars" ) {
        min_ani = 0.995
        min_af = 1.0
        reps = "seqhash"
    } else if ( "${cluster_level}" == "species" ) {
        min_ani = 0.95
        min_af = 0.85
        reps = "genomovar"
    }

    if ( file("${params.uhvdb_dir}/${cluster_level}_graph.tsv.gz").exists() ) {
        ch_uhvdb_graph = channel.fromPath("${params.uhvdb_dir}/${cluster_level}_graph.tsv.gz")
        ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/metadata.tsv.gz")
    } else {
        ch_uhvdb_graph = channel.of([[]])
        ch_uhvdb_metadata_tsv_gz = channel.of([[]])
    }

    //-------------------------------------------
    // MODULE: VCLUST_NEW2ALL
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // outputs:
    // - [ [ meta ], *.vclust_gani_new2all.tsv.gz ]
    // steps:
    // - Build reference DB (script)
    // - Compare query to reference (script)
    // - Convert output format (script)
    // - Align with LZ-ANI (script)
    // - Extract gANIs (script)
    // - Cleanup (script)
    //--------------------------------------------
    if ( file("${params.uhvdb_dir}/${cluster_level}_graph.tsv.gz").exists() ) {
        VCLUST_NEW2ALL(
            new_reps_fna_gz.combine(old_reps_fna_gz.map { meta, fna_gz -> fna_gz }),
            min_ani,
            min_af
        )

        UHVDB_REPGRAPH(
            new_reps_fna_gz.combine(old_reps_fna_gz.map { meta, fna_gz -> fna_gz }),
            ch_uhvdb_graph
        )
    }

    //-------------------------------------------
    // MODULE: VCLUST_NEW2NEW
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // outputs:
    // - [ [ meta ], virus.vclust_gani_new2new.tsv.gz ]
    // steps:
    // - Run vClust (script)
    // - Extract gANIs (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------
    VCLUST_NEW2NEW(
        new_reps_fna_gz,
        min_ani,
        min_af
    )

    //-------------------------------------------
    // MODULE: MCL
    // inputs:
    // - [ [ meta ], [ *.vclust_gani_new2all.tsv.gz ... ] ]
    // - [ [ meta ], *.mcl.gz ]
    // steps:
    // - Decompress (script)
    // - Run MCL (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------
    if ( file("${params.uhvdb_dir}/${cluster_level}_graph.tsv.gz").exists() ) {
        ch_mcl_input = VCLUST_NEW2NEW.out.gani_gz
            .combine( UHVDB_REPGRAPH.out.gani_gz.map { _meta, gani_gz -> [ gani_gz ] } )
    } else {
        ch_mcl_input = VCLUST_NEW2NEW.out.gani_gz
    }

    UHVDB_CATNOHEADER(
        ch_mcl_input.map { _meta, tsv_gz -> [ [ id:'hq_hc_' + cluster_level + '_gani' ], tsv_gz, 'tsv.gz' ] },
        "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/"
    )

    MCL(
        UHVDB_CATNOHEADER.out.combined.map { _meta, gani_gz -> [ [ id:'hq_hc_' + cluster_level ], gani_gz ] }
    )

    //-------------------------------------------
    // MODULE: UHVDB_ANIREPS
    // inputs:
    // - [ [ meta ], virus.fna.gz, ?ref.fna.gz, *.tsv.gz, *_completeness.tsv.gz, *.mcl.gz, ?uhvdb_metadata.tsv.gz ]
    // outputs:
    // - [ [ meta ], *.anireps.fna.gz ]
    // steps:
    // - Extract all IDs (script)
    // - Identify ANI reps (script)
    // - Extract rep sequences (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------   
    if ( file("${params.uhvdb_dir}/${cluster_level}_graph.tsv.gz").exists() ) {
        UHVDB_ANIREPS(
            new_reps_fna_gz.map { meta, fna_gz -> [ meta, fna_gz ] }
                .combine(old_reps_fna_gz.map { meta, fna_gz -> [ meta, fna_gz ] })
                .combine(virus_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
                .combine(completeness_tsv_gz.map { _meta, completeness_tsv_gz -> completeness_tsv_gz })
                .combine(MCL.out.mcl_gz.map { _meta, mcl_gz -> mcl_gz })
                .combine(ch_uhvdb_metadata_tsv_gz),
            "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/",
            "${cluster_level}"
        )
    } else {
        UHVDB_ANIREPS(
            new_reps_fna_gz
                .combine(old_reps_fna_gz)
                .combine(virus_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
                .combine(completeness_tsv_gz.map { _meta, completeness_tsv_gz -> completeness_tsv_gz })
                .combine(MCL.out.mcl_gz.map { _meta, mcl_gz -> mcl_gz })
                .combine(ch_uhvdb_metadata_tsv_gz),
            "${params.output_dir}/${params.new_release_id}_outputs/${cluster_level}_cluster/",
            "${cluster_level}"
        )
    }

    emit:
    gani_tsv_gz         = UHVDB_CATNOHEADER.out.combined
    cluster_info_tsv_gz = UHVDB_ANIREPS.out.tsv_gz
    new_reps_fna_gz     = UHVDB_ANIREPS.out.new_fna_gz
    old_reps_fna_gz     = UHVDB_ANIREPS.out.old_fna_gz
}
