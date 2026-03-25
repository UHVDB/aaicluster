/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCITONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// MODULES

include { COVERM_CONTIG     } from '../../../modules/local/coverm/contig'
include { INSTRAIN_COMPARE  } from '../../../modules/local/instrain/compare'
include { INSTRAIN_PROFILE  } from '../../../modules/local/instrain/profile'
include { SYLPH_PROFILE     } from '../../../modules/local/sylph/profile'


workflow REFERENCEANALYZE {

    take:
    ch_preprocessed_spring
    uhvdb_species_syldb
    hq_virus_fna_gz

    main:

    // create channel from bacterial sylph sketch
    ch_bac_syldb  = channel.fromPath("${params.bacterial_sylph_db}")

    //
    // MODULE: Identify contained genomes with sylph
    //
    SYLPH_PROFILE(
        ch_preprocessed_spring,
        uhvdb_species_syldb.first(),
        ch_bac_syldb.first()
    )

    //
    // MODULE: Align reads to contained genomes
    //
    COVERM_CONTIG(
        ch_preprocessed_spring.combine(SYLPH_PROFILE.out.tsv_gz, by:0),
        hq_virus_fna_gz.first()
    )

    // //
    // // MODULE: Assign activity score to each reference genome
    // //
    // UHVDB_REFERENCESCORE(
    //     COVERM_CONTIG.out.tsv_gz, // breadth of coverage
    //     channel.fromPath("${params.uhvdb_dir}/uhvdb_classify.tsv.gz").first(), // DTRs, genetic code
    //     channel.fromPath("${params.uhvdb_dir}/uhvdb_hqfilter.tsv.gz").first(), // more accurate aai completeness estimates
    //     channel.fromPath("${params.uhvdb_dir}/uhvdb_lifestyle.tsv.gz").first() // virulent identification
    // )

    // emit:
    // activity_score_tsv       = UHVDB_ACTIVITYSCORE.out.tsv (for assembly-based analysis)
}
