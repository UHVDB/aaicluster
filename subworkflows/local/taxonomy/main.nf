/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// MODULES
include { DIAMOND_BLASTP                } from '../../../modules/local/diamond/blastp'
include { DIAMOND_BLASTPSELF            } from '../../../modules/local/diamond/blastpself'
include { DIAMOND_MAKEDB                } from '../../../modules/local/diamond/makedb'
include { ICTV_VMRTOFASTA               } from '../../../modules/local/ictv/vmrtofasta'
include { PROTEINSIMILARITY_SELFSCORE   } from '../../../modules/local/proteinsimilarity/selfscore'
include { PROTEINSIMILARITY_NORMSCORE   } from '../../../modules/local/proteinsimilarity/normscore'
include { PYRODIGALGV                   } from '../../../modules/local/pyrodigalgv'
include { SEQKIT_SPLIT2                 } from '../../../modules/local/seqkit/split2'
include { UHVDB_CATHEADER               } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_TAXONOMY                } from '../../../modules/local/uhvdb/taxonomy'

workflow TAXONOMY {

    take:
    virus_fna_gz    // channel: [ [ meta ], fna.gz ]
    classify_tsv_gz // channel: [ [ meta ], tsv.gz ]
    vmr_url         // channel: [ vmr.xlsx ]

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def taxonomy_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/taxonomy/new_genomovars_ictv_taxonomy.tsv.gz"
    def ictv_hits_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/taxonomy/new_genomovars_ictv_normscore.tsv.gz"

    if ( file(taxonomy_tsv_gz_path).exists() && file(ictv_hits_tsv_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping TAXONOMY workflow."
    
        ch_taxonomy_tsv_gz    = channel.fromPath(taxonomy_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars_ictv_taxonomy" ], tsv_gz ] }
        ch_ictv_hits_tsv_gz   = channel.fromPath(ictv_hits_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars_ictv_normscore" ], tsv_gz ] }
    } else {

        ch_ictv_vmr = channel.fromPath(vmr_url)
            .map { xlsx ->
                [ [ id: "${xlsx.getBaseName()}" ], xlsx ]
            }

        //
        // MODULE: Split fasta into chunks
        //
        SEQKIT_SPLIT2(
            virus_fna_gz,
            params.taxonomy_split_size
        )
        ch_split_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_gz ->
                [ [ id: fna_gz.getBaseName().replace(".fasta", "") ], fna_gz ]
            }

        def vmr_dmnd = params.vmr_dmnd ? file(params.vmr_dmnd).exists() : false

        // Prepare ICTV DIAMOND database
        if (!vmr_dmnd) {
            //
            // MODULE: Create a fasta file of ICTV VMR sequences from the provided Excel file (script)∂
            //
            ICTV_VMRTOFASTA(
                ch_ictv_vmr
            )

            //
            // MODULE: Predict genes and make a DIAMOND database from the ICTV VMR fasta file
            //
            DIAMOND_MAKEDB(
                ICTV_VMRTOFASTA.out.fna_gz
            )
            ch_vmr_dmnd = DIAMOND_MAKEDB.out.dmnd
        } else {
            ch_vmr_dmnd = channel.fromPath(params.vmr_dmnd)
                .map { dmnd ->
                    [ [ id: "${dmnd.getBaseName()}" ], dmnd ]
                }
        }

        //
        // MODULE: Predict genes and align to ICTV VMRs with DIAMOND BLASTP (script)∂
        //
        DIAMOND_BLASTP(
            ch_split_fna_gz.combine(ch_vmr_dmnd.map { _meta, dmnd -> dmnd }),
        )

        //
        // MODULE: Align to self with DIAMOND BLASTP
        //
        DIAMOND_BLASTPSELF(
            DIAMOND_BLASTP.out.faa_gz
        )

        //
        // MODULE: Calculate self-score using summed bitscores
        //
        PROTEINSIMILARITY_SELFSCORE(
            DIAMOND_BLASTPSELF.out.tsv_gz
        )

        //
        // MODULE: Calculate normalized score by dividing summed bitscore to ICTV VMRs by self-score∂
        //
        ch_normscore_input = PROTEINSIMILARITY_SELFSCORE.out.tsv_gz.combine(DIAMOND_BLASTP.out.tsv_gz, by:0)
        PROTEINSIMILARITY_NORMSCORE(
            ch_normscore_input
        )

        //
        // MODULE: Combine normalized scores
        //
        ch_catheader_input = PROTEINSIMILARITY_NORMSCORE.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_genomovars_ictv_normscore' ], tsv_gz, 1, 'tsv.gz' ] }
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/taxonomy"
        )

        //
        // MODULE: Assign taxonomy to UHVDB sequences based on normalized scores and ICTV VMR taxonomy
        //
        UHVDB_TAXONOMY(
            UHVDB_CATHEADER.out.combined.map { _meta, tsv_gz -> [ [ id:'new_genomovars_ictv_taxonomy' ], tsv_gz ] },
            classify_tsv_gz,
            ch_ictv_vmr
        )
        ch_taxonomy_tsv_gz = UHVDB_TAXONOMY.out.tsv_gz
        ch_ictv_hits_tsv_gz = UHVDB_CATHEADER.out.combined
    }

    emit:
    taxonomy_tsv_gz     = ch_taxonomy_tsv_gz
    ictv_hits_tsv_gz    = ch_ictv_hits_tsv_gz
}
