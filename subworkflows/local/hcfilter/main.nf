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
include { GENOMAD_DOWNLOADHALLMARKS } from '../../../modules/local/genomad/downloadhallmarks/main.nf'
include { GENOMAD_HMMSEARCH         } from '../../../modules/local/genomad/hmmsearch/main.nf'
include { SEQKIT_SPLIT2             } from '../../../modules/local/seqkit/split2'
include { UHVDB_CATHEADER           } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_CATNOHEADER         } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_UNCERTAIN           } from '../../../modules/local/uhvdb/uncertain'

// SUBWORKFLOWS
include { ANICLUSTER                } from '../../../subworkflows/local/anicluster/main.nf'

workflow HCFILTER {

    take:
    hq_viruses_fna_gz
    classify_tsv_gz

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def hcfilter_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/hcfilter/new_hcfilter.tsv.gz"
    def hq_hc_viruses_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/hcfilter/new_hq_hc_viruses.fna.gz"

    if ( file(hcfilter_tsv_gz_path).exists() && file(hq_hc_viruses_fna_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping HCFILTER workflow."
    
        ch_hqfilter_tsv_gz     = channel.fromPath(hcfilter_tsv_gz_path).map { tsv_gz -> [ [ id:"new_hqfilter" ], tsv_gz ] }
        ch_hq_hc_viruses_fna_gz   = channel.fromPath(hq_hc_viruses_fna_gz_path).map { fna_file -> [ [ id:"new_hq_hc_viruses" ], fna_file ] }
    } else {

        //
        // MODULE: Download hallmark HMMs and metadata from Genomad
        //
        GENOMAD_DOWNLOADHALLMARKS()

        //
        // MODULE: Extract uncertain viruses from classify output
        //
        UHVDB_UNCERTAIN(
            hq_viruses_fna_gz.combine(classify_tsv_gz.map { _meta, tsv_gz -> return [ tsv_gz ] }),
        )

        //
        // MODULE: Split uncertain viruses into batches for HMMsearch processing
        //
        SEQKIT_SPLIT2(
            UHVDB_UNCERTAIN.out.uncertain_fna_gz,
            params.hmmsearch_split_size
        )
        ch_split_viruses_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_gz ->
                [ [ id: fna_gz.getBaseName().replace(".fna", "") ], fna_gz ]
            }

        //
        // MODULE: Perform HMMsearch for Genomad hallmarks on uncertain viruses
        //
        GENOMAD_HMMSEARCH(
            ch_split_viruses_fna_gz,
            GENOMAD_DOWNLOADHALLMARKS.out.hmm,
            GENOMAD_DOWNLOADHALLMARKS.out.tsv_gz
        )

        //
        // MODULE: Combine HMMsearch output TSVs into a single file with a header
        //
        ch_catheader_input = GENOMAD_HMMSEARCH.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_hcfilter' ], tsv_gz, 1, 'tsv.gz' ] }
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/hcfilter"
        )

        //
        // MODULE: Combine certain and hmm-passing virus FASTA files into a single file
        //
        ch_catnoheader_input = GENOMAD_HMMSEARCH.out.fna_gz.mix( UHVDB_UNCERTAIN.out.certain_fna_gz ).map { _meta, fna_gz -> fna_gz }.collect().map { fna_gz -> [ [ id:'new_hq_hc_viruses' ], fna_gz, 'fna.gz' ] }
        UHVDB_CATNOHEADER(
            ch_catnoheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/hcfilter"
        )

        ch_hcfilter_tsv_gz     = UHVDB_CATHEADER.out.combined
        ch_hq_hc_viruses_fna_gz   = UHVDB_CATNOHEADER.out.combined
    }

    emit:
    hcfilter_tsv_gz             = ch_hcfilter_tsv_gz
    hq_hc_viruses_fna_gz        = ch_hq_hc_viruses_fna_gz
}

