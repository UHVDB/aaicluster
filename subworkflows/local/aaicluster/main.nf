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
            } catch (java.util.zip.ZipException e) {
                log.debug "[rmEmptyTsvss]: ${tsv} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (EOFException) {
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


// SUBWORKFLOWS
include { MCLCLUSTER as MCLCLUSTER_SUBFAMILY    } from '../../../subworkflows/local/mclcluster'
include { MCLCLUSTER as MCLCLUSTER_GENUS        } from '../../../subworkflows/local/mclcluster'
include { MCLCLUSTER as MCLCLUSTER_SUBGENUS     } from '../../../subworkflows/local/mclcluster'

workflow AAICLUSTER {

    take:
    species_reps_fna_gz // channel: [ [ meta ], virus.species_reps.fna.gz ]

    main:

    if ( file("${params.uhvdb_dir}/species_reps.faa.gz").exists() ) {
        ch_uhvdb_species_reps_faa_gz = channel.fromPath("${params.uhvdb_dir}/species_reps.faa.gz")
    } else {
        ch_uhvdb_species_reps_faa_gz = channel.empty()
    }

    //-------------------------------------------
    // MODULE: SEQKIT_SPLIT
    // inputs:
    // - [ [ meta ], species_reps.fna.gz ]
    // outputs:
    // - [ [ meta ], [ species_reps.part_*.fna.gz ... ] ]
    // steps:
    // - Split fasta into chunks (script)
    //--------------------------------------------
    SEQKIT_SPLIT2(
        species_reps_fna_gz,
        params.aaicluster_split_size
    )
    ch_split_viruses_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
        .map { _meta, fna_gzs -> fna_gzs }
        .flatten()
        .map { fna_gz ->
            [ [ id: fna_gz.getBaseName().replace(".fna", "") ], fna_gz ]
        }

    //-------------------------------------------
    // MODULE: DIAMOND_MAKENEWDB
    // inputs:
    // - [ [ meta ], species_reps.fna.gz ]
    // outputs:
    // - [ [ meta ], species_reps.dmnd ]
    // steps:
    // - Convert FNA to FAA (script)
    // - Create DIAMOND database (script)
    // - Cleanup (script)
    //--------------------------------------------
    DIAMOND_MAKENEWDB(
        species_reps_fna_gz
    )

    //-------------------------------------------
    // MODULE: DIAMOND_MAKEOLDDB
    // inputs:
    // - [ [ meta ], uhvdb_species_reps.faa.gz ]
    // outputs:
    // - [ [ meta ], uhvdb_species_reps.dmnd ]
    // steps:
    // - Convert FNA to FAA (script)
    // - Create DIAMOND database (script)
    // - Cleanup (script)
    //--------------------------------------------
    DIAMOND_MAKEOLDDB(
        ch_uhvdb_species_reps_faa_gz
    )

    //-------------------------------------------
    // MODULE: DIAMOND_NEWBLASTP
    // inputs:
    // - [ [ meta ], species_reps.part_*.fna.gz ]
    // - [ [ meta ], species_reps.dmnd ]
    // outputs:
    // - [ [ meta ], species_reps.part_*.blastp.tsv.gz ]
    // - [ [ meta ], species_reps.part_*.faa.gz ]
    // steps:
    // - Convert FNA to FAA (script)
    // - Run DIAMOND (script)
    // - Compress (script)
    //--------------------------------------------
    ch_diamond_blastp_input = ch_split_viruses_fna_gz
        .combine(DIAMOND_MAKENEWDB.out.dmnd.map { _meta, dmnd -> [ dmnd ] })
    DIAMOND_NEWBLASTP(
        ch_diamond_blastp_input
    )

    //-------------------------------------------
    // MODULE: DIAMOND_OLDBLASTP
    // inputs:
    // - [ [ meta ], species_reps.part_*.fna.gz ]
    // - [ [ meta ], uhvdb_species_reps.dmnd ]
    // outputs:
    // - [ [ meta ], species_reps.part_*.blastp.tsv.gz ]
    // - [ [ meta ], species_reps.part_*.faa.gz ]
    // steps:
    // - Convert FNA to FAA (script)
    // - Run DIAMOND (script)
    // - Compress (script)
    //--------------------------------------------
    ch_diamond_blastp_input = DIAMOND_NEWBLASTP.out.faa_gz
        .combine(DIAMOND_MAKEOLDDB.out.dmnd)
    DIAMOND_OLDBLASTP(
        ch_diamond_blastp_input
    )

    //-------------------------------------------
    // MODULE: DIAMOND_BLASTPSELF
    // inputs:
    // - [ [ meta ], species_reps.part_*.faa.gz ]
    // outputs:
    // - [ [ meta ],  species_reps.part_*.blastpself.tsv.gz ]
    // steps:
    // - Make self DB (script)
    // - Align to self (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------
    DIAMOND_BLASTPSELF(
        DIAMOND_NEWBLASTP.out.faa_gz
    )

    //-------------------------------------------
    // MODULE: PROTEINSIMILARITY_SELFSCORE
    // inputs:
    // - [ [ meta ], species_reps.part_*.blastpself.tsv.gz ]
    // outputs:
    // - [ [ meta ], species_reps.part_*.selfscore.tsv.gz ]
    // steps:
    // - Calculate self score (script)
    // - Compress (script)
    //--------------------------------------------
    PROTEINSIMILARITY_SELFSCORE(
        DIAMOND_BLASTPSELF.out.tsv_gz
    )

    //-------------------------------------------
    // MODULE: PROTEINSIMILARITY_NORMSCORE
    // inputs:
    // - [ [ meta ], species_reps.part_*.selfscore.tsv.gz, species_reps.part_*.blastp.tsv.gz ]
    // outputs:
    // - [ [ meta ], species_reps.part_*.normscore.tsv.gz ]
    // steps:
    // - Calculate normalized score (script)
    // - Compress (script)
    //--------------------------------------------
    ch_normscore_input = PROTEINSIMILARITY_SELFSCORE.out.tsv_gz
        .combine(DIAMOND_NEWBLASTP.out.tsv_gz, by:0)
        .mix(
            PROTEINSIMILARITY_SELFSCORE.out.tsv_gz
                .combine(DIAMOND_OLDBLASTP.out.tsv_gz, by:0)
        )
    PROTEINSIMILARITY_NORMSCORE(
        ch_normscore_input
    )

    //-------------------------------------------
    // MODULE: UHVDB_CATNOHEADER
    // inputs:
    // - [ [ meta ], [ norm_score.part_*.tsv.gz ... ] ]
    // outputs:
    // - [ [ meta ], aaicluster.tsv.gz ]
    // steps:
    // - Combine files (script)
    //--------------------------------------------
    ch_catnoheader_input = PROTEINSIMILARITY_NORMSCORE.out.tsv_gz
        .map { meta, tsv_gz -> [ tsv_gz ] }
        .collect()
        .map { tsv_gz -> [ [ id:'hq_hc_species_proteinsimilarity' ], tsv_gz, 'tsv.gz' ] }
    UHVDB_CATNOHEADER(
        ch_catnoheader_input,
        "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/"
    )


    //-------------------------------------------
    // MODULE: MCL
    // inputs:
    // - [ [ meta ], aaicluster.pruned.tsv.gz ]
    // outputs:
    // - [ [ meta ], aaicluster.mcl.gz ]
    // steps:
    // - Decompress (script)
    // - Run MCL (script)
    //--------------------------------------------
    MCL(
        UHVDB_CATNOHEADER.out.combined.map { _meta, tsv_gz -> [ [ id:'family' ], tsv_gz ] }
    )

    //-------------------------------------------
    // SUBWORKFLOW: MCLCLUSTER_SUBFAMILY
    // inputs:
    // - [ [ meta ], aaicluster.pruned.tsv.gz ]
    // - [ [ meta ], aaicluster.mcl.gz ]
    // - similarity_threshold
    // outputs:
    // - [ [ meta ], aaicluster.mcl.gz ]
    // steps:
    // - UHVDB_PRUNE (module)
    // - MCL (script)
    //--------------------------------------------
    ch_mcl_subfamily_input = rmEmptyTsvs(UHVDB_CATNOHEADER.out.combined).map { _meta, tsv_gz -> [ [ id: 'subfamily' ], tsv_gz ] }
        .combine(MCL.out.mcl_gz.map { _meta, mcl_gz -> [ mcl_gz ] })
    MCLCLUSTER_SUBFAMILY(
        ch_mcl_subfamily_input,
        32.0
    )

    //-------------------------------------------
    // SUBWORKFLOW: MCLCLUSTER_GENUS
    // inputs:
    // - [ [ meta ], aaicluster.pruned.tsv.gz ]
    // - [ [ meta ], aaicluster.mcl.gz ]
    // - similarity_threshold
    // outputs:
    // - [ [ meta ], aaicluster.mcl.gz ]
    // steps:
    // - UHVDB_PRUNE (module)
    // - MCL (script)
    //--------------------------------------------
    ch_mcl_genus_input = rmEmptyTsvs(MCLCLUSTER_SUBFAMILY.out.tsv_gz).map { _meta, tsv_gz -> [ [ id: 'genus' ], tsv_gz ] }
        .combine(MCLCLUSTER_SUBFAMILY.out.mcl_gz.map { _meta, mcl_gz -> [ mcl_gz ] })
    MCLCLUSTER_GENUS(
        ch_mcl_genus_input,
        65.0
    )

    //-------------------------------------------
    // SUBWORKFLOW: MCLCLUSTER_SUBGENUS
    // inputs:
    // - [ [ meta ], aaicluster.pruned.tsv.gz ]
    // - [ [ meta ], aaicluster.mcl.gz ]
    // - similarity_threshold
    // outputs:
    // - [ [ meta ], aaicluster.mcl.gz ]
    // steps:
    // - UHVDB_PRUNE (module)
    // - MCL (script)
    //--------------------------------------------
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

    // MODULE: UHVDB_AAICLUSTER
    // Create a genome-to-AAIcluster mapping file
    UHVDB_AAICLUSTER(
        species_reps_fna_gz.map { _meta, fna_gz -> [ [ id:'hq_hc_species_aai_clusters' ], fna_gz ] },
        MCL.out.mcl_gz,
        ch_subfamily_mcl_gz,
        ch_genus_mcl_gz,
        ch_subgenus_mcl_gz,
        "${params.output_dir}/${params.new_release_id}_outputs/aaicluster/"
    )

    emit:
    gani_tsv_gz         = UHVDB_CATNOHEADER.out.combined
    aaicluster_tsv_gz   = UHVDB_AAICLUSTER.out.tsv_gz
}
