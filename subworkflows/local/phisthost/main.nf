/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PHIST_BUILD       } from '../../../modules/local/phist/build'
include { PHIST_UHBDB       } from '../../../modules/local/phist/uhbdb'
include { UHVDB_PHISTHOST   } from '../../../modules/local/uhvdb/phisthost'
include { SEQKIT_GREP       } from '../../../modules/local/seqkit/grep'

workflow PHISTHOST {

    take:
    fna_gz

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def phisthost_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/phisthost/new_genomovars_phisthost.tsv.gz"
    def phist_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/phisthost/new_genomovars_phist.tsv.gz"

    if ( file(phisthost_tsv_gz_path).exists() && file(phist_tsv_gz_path).exists() ) {
        log.warn "Output files already exist. Skipping PHISTHOST workflow."
    
        ch_phisthost_tsv_gz    = channel.fromPath(phisthost_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars" ], tsv_gz ] }
        ch_phist_tsv_gz   = channel.fromPath(phist_tsv_gz_path).map { tsv_gz -> [ [ id:"new_genomovars" ], tsv_gz ] }
    } else {

        //
        // MODULE: Create a phist database from virus sequences
        //
        PHIST_BUILD(
            fna_gz
        )

        //
        // MODULE: Split UHBDB into chunks and run phist against each chunk
        //
        ch_subdirs = channel
            .fromPath("${params.uhbdb_dir}/**/*.agc", checkIfExists: true)
            .flatten()
            .collate(10)
            .toList()
            .flatMap { files -> files.withIndex() }
            .map { file, index ->
                [ [ id: 'chunk_' + index ], file ]
            }

        PHIST_UHBDB(
            ch_subdirs,
            PHIST_BUILD.out.kdb.first()
        )

        //
        // MODULE: Combine results and extract phist host taxonomy
        //
        UHVDB_PHISTHOST(
            PHIST_UHBDB.out.csv_gz.map { _meta, csv_gz -> csv_gz }.collect().map { csv_gz -> [ [ id:'new_genomovars' ], csv_gz ] },
            channel.fromPath(params.uhbdb_dir)
        )
        ch_phisthost_tsv_gz = UHVDB_PHISTHOST.out.phisthost_tsv_gz
        ch_phist_tsv_gz = UHVDB_PHISTHOST.out.phist_tsv_gz
    }

    emit:
    phisthost_tsv_gz    = ch_phisthost_tsv_gz
    phist_tsv_gz        = ch_phist_tsv_gz
}

