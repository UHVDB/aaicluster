/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// MODULES
include { BACPHLIP          } from '../../../modules/local/bacphlip'
include { SEQKIT_SPLIT2     } from '../../../modules/local/seqkit/split2'
include { UHVDB_CATHEADER   } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_LIFESTYLE   } from '../../../modules/local/uhvdb/lifestyle'

workflow LIFESTYLE {

    take:
    virus_fna_gz
    classify_tsv_gz
    pharokka_tsv_gz
    phold_tsv_gz
    empathi_csv_gz
    protein2hash_tsv_gz 

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def lifestyle_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/lifestyle/new_genomovars_lifestyle.tsv.gz"

    if ( file(lifestyle_tsv_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping LIFESTYLE workflow."
    
        ch_lifestyle_tsv_gz    = channel.fromPath(lifestyle_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars_lifestyle" ], tsv_gz ] }
    } else {

        //
        // MODULE: Split sequences for BACPHLIP
        //
        SEQKIT_SPLIT2(
            virus_fna_gz,
            params.bacphlip_split_size
        )
        ch_split_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_gz ->
                [ [ id: fna_gz.getBaseName().replace(".fna", "") ], fna_gz ]
            }

        //
        // MODULE: Run BACPHLIP on split sequences
        //
        BACPHLIP(
            ch_split_fna_gz
        )

        //
        // MODULE: Combine BACPHLIP results
        //
        ch_catheader_input = BACPHLIP.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_genomovars_bacphlip' ], tsv_gz, 1, 'tsv.gz' ] }
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/lifestyle"
        )

        //
        // MODULE: Combine BACPHLIP results with other lifestyle-related annotations and classify lifestyle
        //
        UHVDB_LIFESTYLE(
            UHVDB_CATHEADER.out.combined.map { _meta, tsv_gz -> [ [ id:'new_genomovars' ], tsv_gz ] },
            classify_tsv_gz,
            pharokka_tsv_gz,
            phold_tsv_gz,
            empathi_csv_gz,
            protein2hash_tsv_gz
        )

        ch_lifestyle_tsv_gz = UHVDB_LIFESTYLE.out.tsv_gz

    }

    emit:
    lifestyle_tsv_gz = ch_lifestyle_tsv_gz
}

