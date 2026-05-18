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
include { UHVDB_CATNOHEADER     } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_METADATA        } from '../../../modules/local/uhvdb/metadata'

workflow UPDATE {

    take:
    uhvdb_seqhasher_tsv_gz  // [ [ meta ], seqhasher.tsv.gz ]
    uhvdb_mapping_tsv_gz   // [ [ meta ], mapping.tsv.gz ]
    uhvdb_classify_tsv_gz     // [ [ meta ], classify.tsv.gz ]
    uhvdb_hqfilter_tsv_gz     // [ [ meta ], hqfilter.tsv.gz ]
    uhvdb_hcfilter_tsv_gz     // [ [ meta ], hcfilter.tsv.gz ]
    uhvdb_genomovar_gani_tsv_gz  // [ [ meta ], genomovar_gani.tsv.gz ]
    uhvdb_genomovar_info_tsv_gz  // [ [ meta ], genomovar_info.tsv.gz ]
    uhvdb_species_gani_tsv_gz     // [ [ meta ], species_gani.tsv.gz ]
    uhvdb_species_info_tsv_gz     // [ [ meta ], species_info.tsv.gz ]
    uhvdb_taxonomy_tsv_gz     // [ [ meta ], taxonomy.tsv.gz ]
    uhvdb_phisthost_tsv_gz     // [ [ meta ], phisthost.tsv.gz ]
    uhvdb_crisprhost_tsv_gz     // [ [ meta ], crisprhost.tsv.gz ]
    uhvdb_proteinhash_tsv_gz     // [ [ meta ], proteinhash.tsv.gz ]
    uhvdb_protein_faa_gz     // [ [ meta ], protein.faa.gz ]
    uhvdb_bakta_tsv_gz     // [ [ meta ], bakta.tsv.gz ]
    uhvdb_foldseek_tsv_gz     // [ [ meta ], foldseek.tsv.gz ]
    uhvdb_interproscan_tsv_gz     // [ [ meta ], interproscan.tsv.gz ]
    uhvdb_card_tsv_gz     // [ [ meta ], card.tsv.gz ]
    uhvdb_vfdb_tsv_gz     // [ [ meta ], vfdb.tsv.gz ]
    // uhvdb_defensefinder_tsv_gz     // [ [ meta ], defensefinder.tsv.gz ]
    uhvdb_pharokka_tsv_gz       // [ [ meta ], pharokka.tsv.gz ]
    uhvdb_phold_tsv_gz          // [ [ meta ], phold.tsv.gz ]
    uhvdb_empathi_csv_gz        // [ [ meta ], empathi.csv.gz ]
    uhvdb_lifestyle_tsv_gz        // [ [ meta ], lifestyle.tsv.gz ]
    uhvdb_aaicluster_gani_tsv_gz    // [ [ meta ], aaicluster_gani.tsv.gz ]
    uhvdb_aaicluster_tsv_gz        // [ [ meta ], aaicluster.tsv.gz ]

    main:

    if ( file("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz").exists() ) {
        ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz")
        ch_uhvdb_protein_annotations_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_protein_annotations.tsv.gz")
        ch_uhvdb_protein_faa_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_proteins.faa.gz")
            .map { faa_gz -> [ [ id: 'uhvdb_proteins_existing' ], faa_gz ] }
    } else {
        ch_uhvdb_metadata_tsv_gz = channel.of([])
        ch_uhvdb_protein_annotations_tsv_gz = channel.of([])
        ch_uhvdb_protein_faa_gz = channel.of([])
    }

    UHVDB_METADATA(
        uhvdb_seqhasher_tsv_gz,
        uhvdb_mapping_tsv_gz,
        uhvdb_classify_tsv_gz,
        uhvdb_hqfilter_tsv_gz,
        uhvdb_hcfilter_tsv_gz,
        uhvdb_genomovar_info_tsv_gz,
        uhvdb_species_info_tsv_gz,
        uhvdb_aaicluster_tsv_gz,
        uhvdb_taxonomy_tsv_gz,
        uhvdb_crisprhost_tsv_gz,
        uhvdb_phisthost_tsv_gz,
        uhvdb_lifestyle_tsv_gz,
        uhvdb_proteinhash_tsv_gz,
        uhvdb_protein_faa_gz,
        uhvdb_bakta_tsv_gz,
        uhvdb_foldseek_tsv_gz,
        uhvdb_interproscan_tsv_gz,
        uhvdb_card_tsv_gz,
        uhvdb_vfdb_tsv_gz,
        uhvdb_pharokka_tsv_gz,
        uhvdb_phold_tsv_gz,
        uhvdb_empathi_csv_gz,
        ch_uhvdb_metadata_tsv_gz,
        ch_uhvdb_protein_annotations_tsv_gz
    )

    //
    // MODULE: Combine protein files
    //
    UHVDB_CATNOHEADER(
        uhvdb_protein_faa_gz.mix(ch_uhvdb_protein_faa_gz)
            .map { _meta, faa_files -> faa_files }.collect().map { faa_files -> [ [ id:"uhvdb_proteins" ], faa_files, 'faa.gz' ] },
        "${params.output_dir}/uhvdb/"
    )

}

