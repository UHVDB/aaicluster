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
    fna_gz // channel: [ [ meta ], fna.gz ]

    main:

    //-------------------------------------------
    // MODULE: PHIST_BUILD
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // outputs:
    // - [ [ meta ], phist_db/ ]
    // steps:
    // - Decompress (script)
    // - Create DB (script)
    // - Cleanup (script)
    //--------------------------------------------
    PHIST_BUILD(
        fna_gz
    )

    //-------------------------------------------
    // MODULE: PHIST_ARIA2C
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // outputs:
    // - [ [ meta ], phist_db/ ]
    // steps:
    // - Create input file (script)
    // - Download genomes (script)
    // - Run phist (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------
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

    //-------------------------------------------
    // MODULE: UHVDB_PHISTHOST
    // inputs:
    // - [ [ meta ], virus.fna.gz ]
    // - [ [ meta ], uhvdb_phist.csv.gz ]
    // outputs:
    // - [ [ meta ], uhvdb_phisthost.tsv.gz ]
    // steps:
    // - Combine files (script)
    // - Identify consensus host (script)
    // - Extract no host viruses (script)
    // - Compress (script)
    // - Cleanup (script)
    //--------------------------------------------
    UHVDB_PHISTHOST(
        PHIST_UHBDB.out.csv_gz.map { _meta, csv_gz -> csv_gz }.collect().map { csv_gz -> [ [ id:'new_genomovars' ], csv_gz ] }
    )

    emit:
    phisthost_tsv_gz    = UHVDB_PHISTHOST.out.phisthost_tsv_gz
    phist_tsv_gz        = UHVDB_PHISTHOST.out.phist_tsv_gz
}

