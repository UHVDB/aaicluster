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
            } catch (java.util.zip.ZipException e) {
                log.debug "[rmEmptyFastAs]: ${fasta} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (EOFException) {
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
    hq_viruses_fna_gz   // [ [ meta ], hq_viruses.fna.gz ]
    classify_tsv_gz     // [ [ meta ], classify.tsv.gz ]

    main:

    //-------------------------------------------
    // MODULE: GENOMAD_DOWNLOADHALLMARKS
    // outputs:
    // - [ [ meta ], "genomad_1_9_hallmarks.hmm" ]
    // steps:
    // - Download geNomad data (script)
    // - Identify hallmarks (script)
    // - Extract hallmarks (script)
    // - Combine hallmarks (script)
    // - Cleanup (script)
    //--------------------------------------------
    GENOMAD_DOWNLOADHALLMARKS()

    //-------------------------------------------
    // MODULE: UHVDB_UNCERTAIN
    // inputs:
    // - [ [ meta ], virus_genomovar.reps.fna.gz ]
    // - [ [ meta ], uhvdb_classify.tsv.gz ]
    // outputs:
    // - [ [ meta ], virus.uncertain.fna.gz ]
    // steps:
    // - Identify uncertain viruses (script)
    // - Extract uncertain viruses (script)
    // - Cleanup (script)
    //-------------------------------------------
    UHVDB_UNCERTAIN(
        hq_viruses_fna_gz.combine(classify_tsv_gz.map { _meta, tsv_gz -> return [ tsv_gz ] }),
    )

    //-------------------------------------------
    // MODULE: SEQKIT_SPLIT
    // inputs:
    // - [ [ meta ], virus.uncertain.fna.gz ]
    // outputs:
    // - [ [ meta ], [ virus.uncertain.part_*.fna.gz ... ] ]
    // steps:
    // - Split fasta into chunks (script)
    //--------------------------------------------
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

    //-------------------------------------------
    // MODULE: GENOMAD_HMMSEARCH
    // inputs:
    // - [ [ meta ], virus.unique.part_*.fna.gz ]
    // - [ "genomad_1_9_hallmarks.hmm" ]
    // - [ "genomad_metadata_v1.9.tsv.gz" ]
    // outputs:
    // - [ [ meta ], virus.uncertain2confident.part_*.fna.gz ]
    // - [ [ meta ], virus.hmmsearch.part_*.tsv.gz ]
    // steps:
    // - Predict genes (script)
    // - Run hmmsearch (script)
    // - Identify confident viruses (script)
    // - Extract confident viruses (script)
    // - Cleanup (script)
    //-------------------------------------------
    GENOMAD_HMMSEARCH(
        ch_split_viruses_fna_gz,
        GENOMAD_DOWNLOADHALLMARKS.out.hmm,
        GENOMAD_DOWNLOADHALLMARKS.out.tsv_gz
    )

    //-------------------------------------------
    // MODULE: UHVDB_CATHEADER
    // inputs:
    // - [ [ meta ], [ virus.hmmsearch.part_*.tsv.gz ... ] ]
    // outputs:
    // - [ [ meta ], uhvdb_classify.tsv.gz ]
    // steps:
    // - Combine files (script)
    //--------------------------------------------
    ch_catheader_input = GENOMAD_HMMSEARCH.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_hcfilter' ], tsv_gz, 1, 'tsv.gz' ] }
    UHVDB_CATHEADER(
        ch_catheader_input,
        "${params.output_dir}/${params.new_release_id}_outputs/hcfilter"
    )

    //-------------------------------------------
    // MODULE: UHVDB_CATNOHEADER
    // inputs:
    // - [ [ meta ], [ *_uhvdb_hqfilter.fna.gz ... ] ]
    // outputs:
    // - [ [ meta ], uhvdb_classify.fna.gz ]
    // steps:
    // - Combine files (script)
    //--------------------------------------------
    ch_catnoheader_input = GENOMAD_HMMSEARCH.out.fna_gz.mix( UHVDB_UNCERTAIN.out.certain_fna_gz ).map { _meta, fna_gz -> fna_gz }.collect().map { fna_gz -> [ [ id:'new_hq_hc_viruses' ], fna_gz, 'fna.gz' ] }
    UHVDB_CATNOHEADER(
        ch_catnoheader_input,
        "${params.output_dir}/${params.new_release_id}_outputs/hcfilter"
    )

    emit:
    hcfilter_tsv_gz             = UHVDB_CATHEADER.out.combined
    hq_hc_viruses_fna_gz        = UHVDB_CATNOHEADER.out.combined
}

