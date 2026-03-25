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
include { CHECKV_COMPLETENESS   } from '../../../modules/local/checkv/completeness'
include { CHECKV_UPDATE         } from '../../../modules/local/checkv/update'
include { CHECKV_VCLUST         } from '../../../modules/local/checkv/vclust'
include { SEQKIT_SPLIT2         } from '../../../modules/local/seqkit/split2'
include { TRTRIMMER             } from '../../../modules/local/trtrimmer'
include { UHVDB_COMPLETEGENOMES } from '../../../modules/local/uhvdb/completegenomes'
include { UHVDB_CATHEADER       } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_CATNOHEADER     } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_HQFILTER        } from '../../../modules/local/uhvdb/hqfilter'
include { VCLUST_ALL2ALL        } from '../../../modules/local/vclust/all2all'


workflow HQFILTER {

    take:
    mq_viruses_fna_gz
    classify_tsv_gz
    checkv_db

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def hqfilter_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/hqfilter/new_hqfilter.tsv.gz"
    def hq_viruses_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/hqfilter/new_hq_viruses.fna.gz"

    if ( file(hqfilter_tsv_gz_path).exists() && file(hq_viruses_fna_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping HQFILTER workflow."
    
        ch_hqfilter_tsv_gz     = channel.fromPath(hqfilter_tsv_gz_path).map { tsv_gz -> [ [ id:"new_hqfilter" ], tsv_gz ] }
        ch_hq_viruses_fna_gz   = channel.fromPath(hq_viruses_fna_gz_path).map { fna_file -> [ [ id:"new_hq_viruses" ], fna_file ] }
    } else {

        //
        // MODULE: Extract complete genomes from classify output
        //
        ch_complete_genomes_input = classify_tsv_gz
            .combine(mq_viruses_fna_gz.map { _meta, fna_file -> fna_file })
            .map { _meta, tsv_file, fna_gz -> [ [ id:'complete_viruses' ], tsv_file, fna_gz ] }
        
        UHVDB_COMPLETEGENOMES(
            ch_complete_genomes_input
        )

        //
        // MODULE: Trim DTR regions from complete genomes
        //
        TRTRIMMER(
            UHVDB_COMPLETEGENOMES.out.fna_gz
        )

        //
        // MODULE: Perform all-vs-all clustering to dereplicate complete genomes
        //
        VCLUST_ALL2ALL(
            TRTRIMMER.out.fna_gz,
            channel.of([]),
            0.95,
            0.85
        )

        //
        // MODULE: Align dereplicate complete genomes to CheckV database and extract those that are novel
        //
        CHECKV_VCLUST(
            VCLUST_ALL2ALL.out.new_fna_gz,
            checkv_db
        )

        //
        // MODULE: Update CheckV's database with novel complete genomes
        //
        CHECKV_UPDATE(
            CHECKV_VCLUST.out.fna_gz,
            checkv_db
        )

        //
        // MODULE: Split MQ viruses into batches for CheckV processing
        //
        SEQKIT_SPLIT2(
            mq_viruses_fna_gz,
            params.checkv_split_size
        )
        ch_split_viruses_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_file ->
                [ [ id: fna_file.getBaseName().replace(".fna", "") ], fna_file ]
            }

        //
        // MODULE: Run CheckV's completeness modules on MQ viruses
        //
        CHECKV_COMPLETENESS(
            ch_split_viruses_fna_gz,
            CHECKV_UPDATE.out.checkv_db.first()
        )

        //
        // MODULE: Extract HQ viruses based on CheckV AAI completeness estimates
        //
        UHVDB_HQFILTER(
            ch_split_viruses_fna_gz.combine(CHECKV_COMPLETENESS.out.tsv_gz, by:0),
            classify_tsv_gz
        )


        //
        // MODULE: Combine CheckV completeness output TSVs into a single file with a header
        //
        ch_catheader_input = 
            CHECKV_COMPLETENESS.out.tsv_gz.map { _meta, tsv_file -> tsv_file }.collect().map { tsv_file -> [ [ id:'new_hqfilter' ], tsv_file, 1, 'tsv.gz' ] }
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/hqfilter"
        )

        //
        // MODULE: Combine HQ virus FASTA files into a single file
        //
        ch_catnoheader_input = UHVDB_HQFILTER.out.fna_gz.map { _meta, fna_file -> fna_file }.collect().map { fna_file -> [ [ id:'new_hq_viruses' ], fna_file, 'fna.gz' ] }
        UHVDB_CATNOHEADER(
            ch_catnoheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/hqfilter"
        )

        ch_hqfilter_tsv_gz     = UHVDB_CATHEADER.out.combined
        ch_hq_viruses_fna_gz   = UHVDB_CATNOHEADER.out.combined

    }

    emit:
    hq_viruses_fna_gz   = ch_hq_viruses_fna_gz
    hqfilter_tsv_gz     = ch_hqfilter_tsv_gz
}

