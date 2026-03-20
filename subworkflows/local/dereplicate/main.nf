/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// FUNCTIONS
def rmEmptyFastAs(ch_fastas) {
    def ch_nonempty_fastas = ch_fastas
        .filter { _meta, fasta ->
            try {
                file(fasta).countFasta( limit: 1 ) > 0
            } catch (java.util.zip.ZipException _e) {
                log.debug "[rmEmptyFastAs]: ${fasta} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (_EOFException) {
                log.debug "[rmEmptyFastAs]: ${fasta} has an EOFException, this is likely an empty gzipped file."
            }
        }
    return ch_nonempty_fastas
}

// MODULES
include { SEQHASHER                 } from '../../../modules/local/seqhasher'
include { UHVDB_CATHEADER           } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_CATNOHEADER         } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_RENAME              } from '../../../modules/local/uhvdb/rename'
include { UHVDB_CLASSIFYRENAME      } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_CLASSIFYRENAME as UHVDB_HQFILTERRENAME  } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_CLASSIFYRENAME as UHVDB_HCFILTERRENAME  } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_UNIQUEHASH          } from '../../../modules/local/uhvdb/uniquehash'

// SUBWORKFLOWS
include { ANICLUSTER                } from '../../../subworkflows/local/anicluster/main.nf'

workflow DEREPLICATE {

    take:
    hq_hc_viruses_fna_gz    // [ [ meta ], hq_viruses.fna.gz ]
    classify_tsv_gz         // [ [ meta ], classify.tsv.gz ]
    hqfilter_tsv_gz         // [ [ meta ], hqfilter.tsv.gz ]
    hcfilter_tsv_gz         // [ [ meta ], hcfilter.tsv.gz ]

    main:

    if ( !file("${params.uhvdb_dir}/hq_viruses_seqhasher.tsv.gz").exists() ) {
        ch_uhvdb_seqhasher_tsv_gz = channel.of([])
    } else {
        ch_uhvdb_seqhasher_tsv_gz = channel.fromPath("${params.uhvdb_dir}/hq_viruses_seqhasher.tsv.gz")
    }

    if ( !file("${params.uhvdb_dir}/hq_viruses_genomovars.fna.gz").exists() ) {
        ch_uhvdb_genomovar_fna_gz = channel.of([])
    } else {
        ch_uhvdb_genomovar_fna_gz = channel.fromPath("${params.uhvdb_dir}/hq_viruses_genomovars.fna.gz")
            .map { fna_gz -> [ fna_gz ] }
    }

    if ( !file("${params.uhvdb_dir}/hq_hc_viruses_genomovars.fna.gz").exists() ) {
        ch_uhvdb_genomovar_hc_fna_gz = channel.of([])
    } else {
        ch_uhvdb_genomovar_hc_fna_gz = channel.fromPath("${params.uhvdb_dir}/hq_hc_viruses_genomovars.fna.gz")
            .map { fna_gz -> [ fna_gz ] }
    }

    if ( !file("${params.uhvdb_dir}/hq_hc_viruses_metadata.tsv.gz").exists() ) {
        ch_uhvdb_metadata_tsv_gz = channel.of([])
    } else {
        ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/hq_hc_viruses_metadata.tsv.gz")
            .map { tsv_gz -> [ tsv_gz ] }
    }

    //-------------------------------------------
    // MODULE: SEQHASHER
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // - rename (boolean)
    // outputs:
    // - [ [ meta ], uhvdb_hqfilter.tr-trimmer.fna.gz ]
    // steps:
    // - Add prefix (script)
    // - Trim DTRs (script)
    // - Calculate sequence hashes (script)
    // - Compress output (script)
    // - Cleanup (script)
    //-------------------------------------------
    SEQHASHER(
        hq_hc_viruses_fna_gz,
        false
    )

    //-------------------------------------------
    // MODULE: UHVDB_UNIQUEHASH
    // inputs:
    // - [ [ meta ], [ virus.seqhasher.part_*.tsv.gz ... ] ]
    // outputs:
    // - [ [ meta ], virus.unique.tsv.gz ]
    // - [ [ meta ], virus.unique.fna.gz ]
    // steps:
    // - Concatenate TSVs (script)
    // - Identify unique hashes (script)
    // - Write out tsv (script)
    // - Write out fasta (script)
    // - Cleanup (script)
    //-------------------------------------------
    ch_unique_input = SEQHASHER.out.tsv_gz
        .map { _meta, tsv_gz -> [ tsv_gz ] }
        .collect()
        .map { tsv_gzs -> [ [ id:'new_hq_hc_viruses' ], tsv_gzs ] }
    UHVDB_UNIQUEHASH(
        ch_unique_input,
        ch_uhvdb_seqhasher_tsv_gz,
        "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/"
    )

    //-------------------------------------------
    // MODULE: UHVDB_RENAME
    // inputs:
    // - [ [ meta ], [ virus.confident.fna.gz, virus.uncertain2confident.part_*.fna.gz ... ] ]
    // outputs:
    // - [ [ meta ], uhvdb_hc_hq_viruses.fna.gz ]
    // - [ [ meta ], uhvdb_hc_hq_virus.id_mapping.tsv.gz ]
    // steps:
    // - Combine files (script)
    //--------------------------------------------
    ch_rename_input = UHVDB_UNIQUEHASH.out.fna_gz
    UHVDB_RENAME(
        ch_rename_input,
        ch_uhvdb_genomovar_hc_fna_gz,
        "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
    )

    //-------------------------------------------
    // MODULE: UHVDB_CLASSIFYRENAME
    // inputs:
    // - [ [ meta ], uhvdb_classify.tsv.gz ]
    // - [ [ meta ], uhvdb_hc_hq_virus.id_mapping.tsv.gz ]
    // outputs:
    // - [ [ meta ], uhvdb_hc_hq_virus_classify.tsv.gz ]
    // steps:
    // - Replace seq_name in classify.tsv.gz (script)
    // - Compress (script)
    //--------------------------------------------
    UHVDB_CLASSIFYRENAME(
        classify_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_classify' ], tsv_gz ] },
        UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
        "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
    )

    UHVDB_HQFILTERRENAME(
        hqfilter_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_hqfilter' ], tsv_gz ] },
        UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
        "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
    )

    UHVDB_HCFILTERRENAME(
        hcfilter_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_hcfilter' ], tsv_gz ] },
        UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
        "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
    )

    //-------------------------------------------
    // MODULE: ANICLUSTER
    // inputs:
    // - [ [ meta ], virus_derep.reps.fna.gz ]
    // outputs:
    // - [ [ meta ], virus_genomovar.clusters.tsv.gz ]
    // - [ [ meta ], virus_genomovar.reps.fna.gz ]
    // steps:
    // - Run vClust (script)
    // - Extract reps (script)
    // - Compress (script)
    // - Cleanup (script)
    //-------------------------------------------
    ANICLUSTER(
        UHVDB_RENAME.out.new_fna_gz.map { _meta, fna_gz -> [ [ id: 'new_hq_hc_genomovars' ], fna_gz ] },
        channel.of([[]]),
        UHVDB_CLASSIFYRENAME.out.tsv_gz,
        UHVDB_HQFILTERRENAME.out.tsv_gz,
        'genomovars'
    )

    emit:
    seqhasher_tsv_gz            = UHVDB_UNIQUEHASH.out.tsv_gz
    mapping_tsv_gz              = UHVDB_RENAME.out.tsv_gz
    new_unique_fna_gz           = UHVDB_RENAME.out.new_fna_gz
    all_unique_fna_gz           = UHVDB_RENAME.out.all_fna_gz
    new_classify_tsv_gz         = UHVDB_CLASSIFYRENAME.out.tsv_gz
    new_hqfilter_tsv_gz         = UHVDB_HQFILTERRENAME.out.tsv_gz
    new_hcfilter_tsv_gz         = UHVDB_HCFILTERRENAME.out.tsv_gz
    genomovar_new_reps_fna_gz   = ANICLUSTER.out.new_reps_fna_gz
    genomovar_old_reps_fna_gz   = ANICLUSTER.out.old_reps_fna_gz
    genomovars_gani_tsv_gz      = ANICLUSTER.out.gani_tsv_gz
    genomovars_info_tsv_gz      = ANICLUSTER.out.cluster_info_tsv_gz
}
