/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// MODULES
include { SEQKIT_SPLIT2                     } from '../../../modules/local/seqkit/split2'
include { SPACEREXTRACTOR_CREATETARGETDB    } from '../../../modules/local/spacerextractor/createtargetdb'
include { SPACEREXTRACTOR_MAPTOTARGET       } from '../../../modules/local/spacerextractor/maptotarget'
include { UHVDB_CATHEADER                   } from '../../../modules/local/uhvdb/catheader'
include { SEQKIT_GREP                       } from '../../../modules/local/seqkit/grep'

workflow CRISPRHOST {

    take:
    fna_gz

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def crisprhost_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/crisprhost/new_genomovars_crisprhost.tsv.gz"
    def crispr_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/crisprhost/new_genomovars_crispr.tsv.gz"

    if ( file(crisprhost_tsv_gz_path).exists() && file(crispr_tsv_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping CRISPRHOST workflow."
    
        ch_crisprhost_tsv_gz    = channel.fromPath(crisprhost_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars_crisprhost" ], tsv_gz ] }
        ch_crispr_tsv_gz   = channel.fromPath(crispr_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars_crispr" ], tsv_gz ] }
    } else {

        //
        // MODULE: Split virus genomes into smaller chunks for more efficient mapping
        //
        SEQKIT_SPLIT2(
            fna_gz,
            params.crisprhost_split_size
        )
        ch_split_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fasta_file ->
                [ [ id: fasta_file.getBaseName().replace(".fna", "") ], fasta_file ]
            }

        //
        // MODULE: Create target database for spacer mapping
        //
        SPACEREXTRACTOR_CREATETARGETDB(
            ch_split_fna_gz
        )

        //
        // MODULE: Align spacers to target database and determine taxonomy
        //
        ch_spacer_fasta = channel.fromPath(params.spacer_fasta)
            .map { fasta -> [ [ id: 'spacers' ], fasta ] }
        SPACEREXTRACTOR_MAPTOTARGET(
            ch_spacer_fasta.collect(),
            channel.fromPath(params.spacer_info).collect(),
            SPACEREXTRACTOR_CREATETARGETDB.out.db
        )

        //
        // MODULE: Combine results across all chunks
        //
        ch_catheader_input = SPACEREXTRACTOR_MAPTOTARGET.out.se_tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_genomovars_crispr' ], tsv_gz, 1, 'tsv.gz' ] }
            .mix(SPACEREXTRACTOR_MAPTOTARGET.out.crisprhost_tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_genomovars_crisprhost' ], tsv_gz, 1, 'tsv.gz' ] })
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/crisprhost"
        )
        ch_crisprhost_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_genomovars_crisprhost' }
        ch_crispr_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_genomovars_crispr' }
    }

    emit:
    crispr_tsv_gz       = ch_crispr_tsv_gz
    crisprhost_tsv_gz   = ch_crisprhost_tsv_gz

}