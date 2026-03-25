/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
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
include { BAKTA_DOWNLOAD                } from '../../../modules/local/bakta/download'
include { BAKTA_GETMOD                  } from '../../../modules/local/bakta/getmod'
include { BAKTA_PROTEINS                } from '../../../modules/local/bakta/proteins'
include { CARD_DIAMOND                  } from '../../../modules/local/card/diamond'
include { CARD_DOWNLOAD                 } from '../../../modules/local/card/download'
include { DEFENSEFINDER_UPDATE          } from '../../../modules/local/defensefinder/update'
include { DEFENSEFINDER_RUN             } from '../../../modules/local/defensefinder/run'
include { DGRSCAN                       } from '../../../modules/local/dgrscan'
include { EMPATHI_INSTALL               } from '../../../modules/local/empathi/install'
include { EMPATHI_EMPATHI               } from '../../../modules/local/empathi/empathi'
include { EMPATHI_ONLYEMBEDDINGS        } from '../../../modules/local/empathi/onlyembeddings'
include { FOLDSEEK_CREATEDB             } from '../../../modules/local/foldseek/createdb'
include { FOLDSEEK_CREATEDBPROSTT5      } from '../../../modules/local/foldseek/createdbprostt5'
include { FOLDSEEK_EASYSEARCH           } from '../../../modules/local/foldseek/easysearch'
include { INTERPROSCAN_DOWNLOAD         } from '../../../modules/local/interproscan/download'
include { INTERPROSCAN_INTERPROSCAN     } from '../../../modules/local/interproscan/interproscan'
include { PHAROKKA_INSTALLDATABASES     } from '../../../modules/local/pharokka/installdatabases'
include { PHAROKKA_PROTEINS             } from '../../../modules/local/pharokka/proteins'
include { PHOLD_INSTALL                 } from '../../../modules/local/phold/install'
include { PHOLD_PREDICT                 } from '../../../modules/local/phold/predict'
include { PHOLD_COMPARE                 } from '../../../modules/local/phold/compare'
include { PYRODIGALGV                   } from '../../../modules/local/pyrodigalgv'
include { SEQKIT_SPLIT2                 } from '../../../modules/local/seqkit/split2'
include { SEQKIT_SPLIT2 as PROTEIN_SEQKIT_SPLIT2 } from '../../../modules/local/seqkit/split2'
include { UHVDB_CATHEADER               } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_CATNOHEADER             } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_PROTEINHASH             } from '../../../modules/local/uhvdb/proteinhash'
include { UNIREF50VIRUS                 } from '../../../modules/local/uniref50virus'
include { VFDB_DIAMOND                  } from '../../../modules/local/vfdb/diamond'
include { VFDB_DOWNLOAD                 } from '../../../modules/local/vfdb/download'

workflow FUNCTION {

    take:
    virus_fna_gz

    main:

    // Check if final outpout files already exist, and if so, skip the workflow
    def protein2hash_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/hq_hc_genomovars_prothash.tsv.gz"
    def protein_faa_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins.faa.gz"
    def bakta_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_bakta.tsv.gz"
    def foldseek_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_foldseek.tsv.gz"
    def interproscan_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_interproscan.tsv.gz"
    def card_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_card.tsv.gz"
    def vfdb_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_vfdb.tsv.gz"
    def defensefinder_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_defensefinder.tsv.gz"
    def pharokka_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_pharokka.tsv.gz"
    def phold_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_phold.tsv.gz"
    def empathi_csv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/function/new_proteins_empathi.csv.gz"

    if (
        file(protein2hash_tsv_gz_path).exists() &&
        file(protein_faa_gz_path).exists() &&
        file(bakta_tsv_gz_path).exists() &&
        file(foldseek_tsv_gz_path).exists() &&
        file(interproscan_tsv_gz_path).exists() &&
        file(card_tsv_gz_path).exists() &&
        file(vfdb_tsv_gz_path).exists() &&
        file(defensefinder_tsv_gz_path).exists() &&
        file(pharokka_tsv_gz_path).exists() &&
        file(phold_tsv_gz_path).exists() &&
        file(empathi_csv_gz_path).exists()
    ) {
        log.warn "Output files already exist. Skipping FUNCTION workflow."
    
        ch_protein2hash_tsv_gz  = channel.fromPath(protein2hash_tsv_gz_path).map { tsv_gz -> [ [ id:"hq_hc_genomovars" ], tsv_gz ] }
        ch_protein_faa_gz      = channel.fromPath(protein_faa_gz_path).map { faa_gz -> [ [ id:"hq_hc_genomovars" ], faa_gz ] }
        ch_bakta_tsv_gz        = channel.fromPath(bakta_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_bakta" ], tsv_gz ] }
        ch_foldseek_tsv_gz     = channel.fromPath(foldseek_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_foldseek" ], tsv_gz ] }
        ch_interproscan_tsv_gz = channel.fromPath(interproscan_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_interproscan" ], tsv_gz ] }
        ch_card_tsv_gz         = channel.fromPath(card_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_card" ], tsv_gz ] }
        ch_vfdb_tsv_gz         = channel.fromPath(vfdb_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_vfdb" ], tsv_gz ] }
        ch_defensefinder_tsv_gz= channel.fromPath(defensefinder_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_defensefinder" ], tsv_gz ] }
        ch_pharokka_tsv_gz     = channel.fromPath(pharokka_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_pharokka" ], tsv_gz ] }
        ch_phold_tsv_gz        = channel.fromPath(phold_tsv_gz_path).map { tsv_gz -> [ [ id:"new_proteins_phold" ], tsv_gz ] }
        ch_empathi_csv_gz      = channel.fromPath(empathi_csv_gz_path).map { csv_gz -> [ [ id:"new_proteins_empathi" ], csv_gz ] }
    } else {

        //
        // MODULE: Download Bakta database and setup
        //
        BAKTA_DOWNLOAD()

        //
        // MODULE: Download modified Bakta repo
        //
        BAKTA_GETMOD(params.bakta_mod_url)

        //
        // MODULE: Download CARD and create DIAMOND DB
        //
        CARD_DOWNLOAD()

        //
        // MODULE: Download DefenseFinder DB and setup
        //
        DEFENSEFINDER_UPDATE()

        //
        // MODULE: Create a FoldSeek database for viral structures
        //
        ch_virus_structures = channel.fromPath( params.virus_structures ).collect()
        FOLDSEEK_CREATEDB(ch_virus_structures)

        //
        // MODULE: Download InterProScan DB and setup
        //
        INTERPROSCAN_DOWNLOAD()

        //
        // MODULE: Install Empathi and setup models
        //
        EMPATHI_INSTALL()

        //
        // MODULE: Install Pharokka DBs and setup
        //
        PHAROKKA_INSTALLDATABASES()

        //
        // MODULE: Install Phold DB
        //
        PHOLD_INSTALL()

        //
        // MODULE: Download UniRef50 virus sequences
        //
        UNIREF50VIRUS()

        //
        // MODULE: Download VFDB database
        //
        VFDB_DOWNLOAD()

        //
        // MODULE: Split input fasta into smaller chunks for parallel processing
        //
        SEQKIT_SPLIT2(
            virus_fna_gz,
            params.function_split_size
        )
        ch_split_fna_gz = SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, fna_gzs -> fna_gzs }
            .flatten()
            .map { fna_gz ->
                [ [ id: fna_gz.getBaseName().replace(".fasta", "") ], fna_gz ]
            }

        //
        // MODULE: Predict genes with Pyrodigalgv
        //
        PYRODIGALGV(
            ch_split_fna_gz
        )

        //
        // MODULE: Extract new unique proteins by hash
        //
        if ( !file("${params.uhvdb_dir}/uhvdb_proteinhash.tsv.gz").exists() ) {
            ch_uhvdb_prothash_tsv_gz = channel.of([])
        } else {
            ch_uhvdb_prothash_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_proteinhash.tsv.gz")
                .map { tsv_gz -> [ tsv_gz ] }
        }

        ch_unique_input = PYRODIGALGV.out.tsv_gz
            .map { _meta, tsv_gz -> [ tsv_gz ] }
            .collect()
            .map { tsv_gzs -> [ [ id:'hq_hc_genomovars' ], tsv_gzs ] }

        UHVDB_PROTEINHASH(
            ch_unique_input,
            ch_uhvdb_prothash_tsv_gz.first(),
            "${params.output_dir}/${params.new_release_id}_outputs/function/",
        )

        //
        // MODULE: Split predicted proteins into smaller chunks for parallel processing
        //
        PROTEIN_SEQKIT_SPLIT2(
            UHVDB_PROTEINHASH.out.faa_gz,
            100000
        )
        ch_split_faa_gz = PROTEIN_SEQKIT_SPLIT2.out.fastas_gz
            .map { _meta, faa_gzs -> faa_gzs }
            .flatten()
            .map { faa_gz ->
                [ [ id: faa_gz.getBaseName().replace(".faa", "") ], faa_gz ]
            }

        //
        // MODULE: Run Bakta proteins module to annotate predicted proteins
        //
        BAKTA_PROTEINS(
            ch_split_faa_gz,
            BAKTA_DOWNLOAD.out.db.collect(),
            UNIREF50VIRUS.out.faa_gz.collect(),
            BAKTA_GETMOD.out.bakta_mod.collect()
        )

        //
        // MODULE: Convert AA to 3DI for FoldSeek searching
        //
        FOLDSEEK_CREATEDBPROSTT5(
            rmEmptyFastAs(BAKTA_PROTEINS.out.faa_gz),
            FOLDSEEK_CREATEDB.out.weights.collect()
        )

        //
        // MODULE: Search predicted proteins against viral structure database with FoldSeek
        //
        FOLDSEEK_EASYSEARCH(
            FOLDSEEK_CREATEDBPROSTT5.out.db.combine(BAKTA_PROTEINS.out.faa_gz, by:0),
            FOLDSEEK_CREATEDB.out.db.collect()
        )

        //
        // MODULE: Run InterProScan on predicted proteins and annotate with domain information
        //
        INTERPROSCAN_INTERPROSCAN(
            rmEmptyFastAs(FOLDSEEK_EASYSEARCH.out.faa_gz),
            INTERPROSCAN_DOWNLOAD.out.db.collect()
        )

        //
        // MODULE: Run DefenseFinder on predicted proteins to identify defense systems
        //
        DEFENSEFINDER_RUN(
            ch_split_faa_gz,
            DEFENSEFINDER_UPDATE.out.db.collect()
        )

        //-------------------------------------------
        // MODULE: DGRSCAN
        // inputs:
        // - [ [ meta ], virus.unique.part_*.faa.gz ]
        // - [ defensefinder_db ]
        // outputs:
        // - [ [ meta ], virus.part_*.systems.tsv.gz ]
        // steps:
        // - Decompress (script)
        // - Run DGRscan (script)
        // - Compress (script)
        // - Cleanup (script)
        //--------------------------------------------
        // DGRSCAN(
        //     ch_split_fna_gz
        // )

        //
        // MODULE: Run DIAMOND against CARD database to identify AMR genes
        //
        CARD_DIAMOND(
            ch_split_faa_gz,
            CARD_DOWNLOAD.out.dmnd.collect()
        )

        //
        // MODULE: Run DIAMOND against VFDB database to identify virulence factors
        //
        VFDB_DIAMOND(
            ch_split_faa_gz,
            VFDB_DOWNLOAD.out.dmnd.collect()
        )

        //
        // MODULE: Run Pharokka to identify PHROGS using HMMs
        //
        PHAROKKA_PROTEINS(
            ch_split_faa_gz,
            PHAROKKA_INSTALLDATABASES.out.db.collect()
        )

        //
        // MODULE: Convert predicted proteins to 3DI for Phold searching
        //
        PHOLD_PREDICT(
            PHAROKKA_PROTEINS.out.faa_gz,
            PHOLD_INSTALL.out.db.collect()
        )

        //
        // MODULE: Identify PHROGs using foldseek
        //
        PHOLD_COMPARE(
            PHAROKKA_PROTEINS.out.faa_gz.combine(PHOLD_PREDICT.out.predict, by:0),
            PHOLD_INSTALL.out.db.collect()
        )

        //
        // MODULE: Convert predicted proteins to embeddings with Empathi and search against Empathi DB
        //
        EMPATHI_ONLYEMBEDDINGS(
            ch_split_faa_gz,
            EMPATHI_INSTALL.out.models.collect()
        )

        //
        // MODULE: Get empathi annotations for predicted proteins based on embedding similarity
        //
        EMPATHI_EMPATHI(
            EMPATHI_ONLYEMBEDDINGS.out.csv_gz,
            EMPATHI_INSTALL.out.models.collect()
        )

        //
        // MODULE: Combine output files
        //
        ch_catheader_input = (
            BAKTA_PROTEINS.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_bakta' ], tsv_gz, 6, 'tsv.gz' ] }
            // .mix(DGRSCAN.out.txt_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_dgrscan' ], tsv_gz, 1, 'tsv.gz' ] })
            .mix(DEFENSEFINDER_RUN.out.genes_tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_defensefinder' ], tsv_gz, 1, 'tsv.gz' ] })
            .mix(EMPATHI_EMPATHI.out.csv_gz.map { _meta, csv_gz -> csv_gz }.collect().map { csv_gz -> [ [ id:'new_proteins_empathi' ], csv_gz, 1, 'csv.gz' ] })
            .mix(PHAROKKA_PROTEINS.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_pharokka' ], tsv_gz, 1, 'tsv.gz' ] })
            .mix(PHOLD_COMPARE.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_phold' ], tsv_gz, 1, 'tsv.gz' ] })
        )
        UHVDB_CATHEADER(
            ch_catheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/function"
        )
        

        //
        // MODULE: Combine output files
        //
        ch_catnoheader_input = (
            PYRODIGALGV.out.fna_gz.map { _meta, fna_gz -> fna_gz }.collect().map { fna_gz -> [ [ id:'new_proteins_pyrodigalgv' ], fna_gz, 'fna.gz' ] }
            .mix(FOLDSEEK_EASYSEARCH.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_foldseek' ], tsv_gz, 'tsv.gz' ] })
            .mix(INTERPROSCAN_INTERPROSCAN.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_interproscan' ], tsv_gz, 'tsv.gz' ] })
            .mix(CARD_DIAMOND.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_card' ], tsv_gz, 'tsv.gz' ] })
            .mix(VFDB_DIAMOND.out.tsv_gz.map { _meta, tsv_gz -> tsv_gz }.collect().map { tsv_gz -> [ [ id:'new_proteins_vfdb' ], tsv_gz, 'tsv.gz' ] })
        )
        UHVDB_CATNOHEADER(
            ch_catnoheader_input,
            "${params.output_dir}/${params.new_release_id}_outputs/function"
        )

        ch_protein2hash_tsv_gz = UHVDB_PROTEINHASH.out.tsv_gz
        ch_protein_faa_gz = UHVDB_PROTEINHASH.out.faa_gz
        ch_bakta_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_bakta' }
        ch_foldseek_tsv_gz = UHVDB_CATNOHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_foldseek' }
        ch_interproscan_tsv_gz = UHVDB_CATNOHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_interproscan' }
        ch_card_tsv_gz = UHVDB_CATNOHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_card' }
        ch_vfdb_tsv_gz = UHVDB_CATNOHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_vfdb' }
        ch_defensefinder_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_defensefinder' }
        ch_pharokka_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_pharokka' }
        ch_phold_tsv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _tsv_gz -> meta.id == 'new_proteins_phold' }
        ch_empathi_csv_gz = UHVDB_CATHEADER.out.combined.filter { meta, _csv_gz -> meta.id == 'new_proteins_empathi' }
    }

    emit:
    protein2hash_tsv_gz = ch_protein2hash_tsv_gz
    protein_faa_gz      = ch_protein_faa_gz
    // protein_fna_gz      = UHVDB_CATNOHEADER.out.combined.filter { meta, _fna_gz -> meta.id == 'new_proteins_pyrodigalgv' } // (for instrain)
    bakta_tsv_gz        = ch_bakta_tsv_gz
    foldseek_tsv_gz     = ch_foldseek_tsv_gz
    interproscan_tsv_gz = ch_interproscan_tsv_gz
    card_tsv_gz         = ch_card_tsv_gz
    vfdb_tsv_gz         = ch_vfdb_tsv_gz
    defensefinder_tsv_gz= ch_defensefinder_tsv_gz
    pharokka_tsv_gz     = ch_pharokka_tsv_gz // (for lifestyle subworkflow)
    phold_tsv_gz        = ch_phold_tsv_gz // (for lifestyle subworkflow)
    empathi_csv_gz      = ch_empathi_csv_gz // (for lifestyle subworkflow)

}

