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
include { UHVDB_CATHEADER       } from '../../../modules/local/uhvdb/catheader'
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

    // TODO: Write out unique reps FNA file


    // Create updated metadata TSV file
    // Combine classify, hqfilter, hcfilter
    // seqhash, mapping, genomovar cluster,
    // species cluster, aaicluster
    // taxonomy, crispr, phist, lifestyle, function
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
        uhvdb_empathi_csv_gz
    )

    // Create an updated genomovar graph (trim to only current reps)
    // Create an updated species graph (trim to only current reps)
    // Create an updated aaicluster graph (trim to only current reps)

    // Create an updated protein annotations file
    // Create an updated protein FAA


    ch_uhvdb_seqhasher_tsv_gz = uhvdb_seqhasher_tsv_gz
        .map { _meta, tsv_gz -> [ [ id:'uhvdb_seqhasher' ], tsv_gz, 1, 'tsv.gz' ] }

    // if ( !file("${params.uhvdb_dir}/uhvdb_mapping.tsv.gz").exists() ) {
    //     ch_uhvdb_mapping_tsv_gz = uhvdb_mapping_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_mapping' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_mapping_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_mapping.tsv.gz")
    //         .mix(uhvdb_mapping_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_mapping' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // ch_uhvdb_unique_fna_gz = uhvdb_unique_fna_gz
    //     .map { _meta, fna_gz -> [ [ id:'uhvdb_unique_reps' ], fna_gz, 'fna.gz' ] }

    // if ( !file("${params.uhvdb_dir}/uhvdb_classify.tsv.gz").exists() ) {
    //     ch_uhvdb_classify_tsv_gz = uhvdb_classify_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_classify' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_classify_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_classify.tsv.gz")
    //         .mix(uhvdb_classify_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_classify' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_hqfilter.tsv.gz").exists() ) {
    //     ch_uhvdb_hqfilter_tsv_gz = uhvdb_hqfilter_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_hqfilter' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_hqfilter_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_hqfilter.tsv.gz")
    //         .mix(uhvdb_hqfilter_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_hqfilter' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_hcfilter.tsv.gz").exists() ) {
    //     ch_uhvdb_hcfilter_tsv_gz = uhvdb_hcfilter_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_hcfilter' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_hcfilter_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_hcfilter.tsv.gz")
    //         .mix(uhvdb_hcfilter_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_hcfilter' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_genomovars_gani.tsv.gz").exists() ) {
    //     ch_uhvdb_genomovar_gani_tsv_gz = uhvdb_genomovar_gani_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_genomovars_gani' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_genomovar_gani_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_genomovars_gani.tsv.gz")
    //         .mix(uhvdb_genomovar_gani_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_genomovars_gani' ], tsv_gz, 'tsv.gz' ] }
    // }

    // ch_uhvdb_genomovar_info_tsv_gz = uhvdb_genomovar_info_tsv_gz
    //     .map { _meta, tsv_gz -> [ [ id:'uhvdb_genomovars_info' ], tsv_gz, 1, 'tsv.gz' ] }

    // ch_uhvdb_genomovar_reps_fna_gz = uhvdb_genomovar_new_reps_fna_gz.map { _meta, fna_gz -> fna_gz }
    //     .mix(uhvdb_genomovar_old_reps_fna_gz.map { _meta, fna_gz -> fna_gz })
    //     .collect()
    //     .map { fna_gz -> [ [ id:'uhvdb_genomovars_reps' ], fna_gz, 'fna.gz' ] }

    // if ( !file("${params.uhvdb_dir}/uhvdb_species_gani.tsv.gz").exists() ) {
    //     ch_uhvdb_species_gani_tsv_gz = uhvdb_species_gani_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_species_gani' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_species_gani_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_species_gani.tsv.gz")
    //         .mix(uhvdb_species_gani_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_species_gani' ], tsv_gz, 'tsv.gz' ] }
    // }

    // ch_uhvdb_species_info_tsv_gz = uhvdb_species_info_tsv_gz
    //     .map { _meta, tsv_gz -> [ [ id:'uhvdb_species_info' ], tsv_gz, 1, 'tsv.gz' ] }

    // ch_uhvdb_species_reps_fna_gz = uhvdb_species_new_reps_fna_gz.map { _meta, fna_gz -> fna_gz }
    //     .mix(uhvdb_species_old_reps_fna_gz.map { _meta, fna_gz -> fna_gz })
    //     .collect()
    //     .map { fna_gz -> [ [ id:'uhvdb_species_reps' ], fna_gz, 'fna.gz' ] }

    // if ( !file("${params.uhvdb_dir}/uhvdb_ictv_hits.tsv.gz").exists() ) {
    //     ch_uhvdb_ictv_proteinsimilarity_tsv_gz = uhvdb_ictv_hits_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_ictv_proteinsimilarity' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_ictv_proteinsimilarity_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_ictv_hits.tsv.gz")
    //         .mix(uhvdb_ictv_hits_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_ictv_proteinsimilarity' ], tsv_gz, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_ictv_taxonomy.tsv.gz").exists() ) {
    //     ch_uhvdb_ictv_taxonomy_tsv_gz = uhvdb_taxonomy_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_ictv_taxonomy' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_ictv_taxonomy_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_ictv_taxonomy.tsv.gz")
    //         .mix(uhvdb_taxonomy_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_ictv_taxonomy' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_phist.tsv.gz").exists() ) {
    //     ch_uhvdb_phist_tsv_gz = uhvdb_phist_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_phist' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_phist_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_phist.tsv.gz")
    //         .mix(uhvdb_phist_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_phist' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_phisthost.tsv.gz").exists() ) {
    //     ch_uhvdb_phisthost_tsv_gz = uhvdb_phisthost_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_phisthost' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_phisthost_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_phisthost.tsv.gz")
    //         .mix(uhvdb_phisthost_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_phisthost' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_crispr.tsv.gz").exists() ) {
    //     ch_uhvdb_crispr_tsv_gz = uhvdb_crispr_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_crispr' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_crispr_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_crispr.tsv.gz")
    //         .mix(uhvdb_crispr_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_crispr' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_crisprhost.tsv.gz").exists() ) {
    //     ch_uhvdb_crisprhost_tsv_gz = uhvdb_crisprhost_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_crisprhost' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_crisprhost_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_crisprhost.tsv.gz")
    //         .mix(uhvdb_crisprhost_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_crisprhost' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // ch_uhvdb_proteinhash_tsv_gz = uhvdb_proteinhash_tsv_gz
    //     .map { _meta, tsv_gz -> [ [ id:'uhvdb_proteinhash' ], tsv_gz, 1, 'tsv.gz' ] }

    // if ( !file("${params.uhvdb_dir}/uhvdb_protein.faa.gz").exists() ) {
    //     ch_uhvdb_protein_faa_gz = uhvdb_protein_faa_gz
    //         .map { _meta, faa_gz -> [ [ id:'uhvdb_protein' ], faa_gz, 'faa.gz' ] }
    // } else {
    //     ch_uhvdb_protein_faa_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_protein.faa.gz")
    //         .mix(uhvdb_protein_faa_gz.map { _meta, faa_gz -> faa_gz })
    //         .collect()
    //         .map { faa_gz -> [ [ id:'uhvdb_protein' ], faa_gz, 'faa.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_bakta.tsv.gz").exists() ) {
    //     ch_uhvdb_bakta_tsv_gz = uhvdb_bakta_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_bakta' ], tsv_gz, 6, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_bakta_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_bakta.tsv.gz")
    //         .mix(uhvdb_bakta_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_bakta' ], tsv_gz, 6, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_foldseek.tsv.gz").exists() ) {
    //     ch_uhvdb_foldseek_tsv_gz = uhvdb_foldseek_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_foldseek' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_foldseek_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_foldseek.tsv.gz")
    //         .mix(uhvdb_foldseek_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_foldseek' ], tsv_gz, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_interproscan.tsv.gz").exists() ) {
    //     ch_uhvdb_interproscan_tsv_gz = uhvdb_interproscan_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_interproscan' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_interproscan_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_interproscan.tsv.gz")
    //         .mix(uhvdb_interproscan_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_interproscan' ], tsv_gz, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_card.tsv.gz").exists() ) {
    //     ch_uhvdb_card_tsv_gz = uhvdb_card_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_card' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_card_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_card.tsv.gz")
    //         .mix(uhvdb_card_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_card' ], tsv_gz, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_vfdb.tsv.gz").exists() ) {
    //     ch_uhvdb_vfdb_tsv_gz = uhvdb_vfdb_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_vfdb' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_vfdb_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_vfdb.tsv.gz")
    //         .mix(uhvdb_vfdb_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_vfdb' ], tsv_gz, 'tsv.gz' ] }
    // }

    // // if ( !file("${params.uhvdb_dir}/uhvdb_defensefinder.tsv.gz").exists() ) {
    // //     ch_uhvdb_defensefinder_tsv_gz = uhvdb_defensefinder_tsv_gz
    // //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_defensefinder' ], tsv_gz, 1, 'tsv.gz' ] }
    // // } else {
    // //     ch_uhvdb_defensefinder_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_defensefinder.tsv.gz")
    // //         .mix(uhvdb_defensefinder_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    // //         .collect()
    // //         .map { tsv_gz -> [ [ id:'uhvdb_defensefinder' ], tsv_gz, 1, 'tsv.gz' ] }
    // // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_pharokka.tsv.gz").exists() ) {
    //     ch_uhvdb_pharokka_tsv_gz = uhvdb_pharokka_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_pharokka' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_pharokka_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_pharokka.tsv.gz")
    //         .mix(uhvdb_pharokka_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_pharokka' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_phold.tsv.gz").exists() ) {
    //     ch_uhvdb_phold_tsv_gz = uhvdb_phold_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_phold' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_phold_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_phold.tsv.gz")
    //         .mix(uhvdb_phold_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_phold' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_empathi.csv.gz").exists() ) {
    //     ch_uhvdb_empathi_csv_gz = uhvdb_empathi_csv_gz
    //         .map { _meta, csv_gz -> [ [ id:'uhvdb_empathi' ], csv_gz, 1, 'csv.gz' ] }
    // } else {
    //     ch_uhvdb_empathi_csv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_empathi.csv.gz")
    //         .mix(uhvdb_empathi_csv_gz.map { _meta, csv_gz -> csv_gz })
    //         .collect()
    //         .map { csv_gz -> [ [ id:'uhvdb_empathi' ], csv_gz, 1, 'csv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_lifestyle.tsv.gz").exists() ) {
    //     ch_uhvdb_lifestyle_tsv_gz = uhvdb_lifestyle_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_lifestyle' ], tsv_gz, 1, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_lifestyle_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_lifestyle.tsv.gz")
    //         .mix(uhvdb_lifestyle_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_lifestyle' ], tsv_gz, 1, 'tsv.gz' ] }
    // }

    // if ( !file("${params.uhvdb_dir}/uhvdb_aaicluster_gani.tsv.gz").exists() ) {
    //     ch_uhvdb_aaicluster_gani_tsv_gz = uhvdb_aaicluster_gani_tsv_gz
    //         .map { _meta, tsv_gz -> [ [ id:'uhvdb_aaicluster_gani' ], tsv_gz, 'tsv.gz' ] }
    // } else {
    //     ch_uhvdb_aaicluster_gani_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_aaicluster_gani.tsv.gz")
    //         .mix(uhvdb_aaicluster_gani_tsv_gz.map { _meta, tsv_gz -> tsv_gz })
    //         .collect()
    //         .map { tsv_gz -> [ [ id:'uhvdb_aaicluster_gani' ], tsv_gz, 'tsv.gz' ] }
    // }

    // ch_uhvdb_aaicluster_tsv_gz = uhvdb_aaicluster_tsv_gz
    //     .map { _meta, tsv_gz -> [ [ id:'uhvdb_aaicluster' ], tsv_gz, 1, 'tsv.gz' ] }


    // //
    // // MODULE: Combine inputs without a header
    // //
    // ch_catnoheader_input = ch_uhvdb_unique_fna_gz
    //     .mix(ch_uhvdb_genomovar_gani_tsv_gz)
    //     .mix(ch_uhvdb_genomovar_reps_fna_gz)
    //     .mix(ch_uhvdb_species_gani_tsv_gz)
    //     .mix(ch_uhvdb_species_reps_fna_gz)
    //     .mix(ch_uhvdb_ictv_proteinsimilarity_tsv_gz)
    //     .mix(ch_uhvdb_protein_faa_gz)
    //     .mix(ch_uhvdb_foldseek_tsv_gz)
    //     .mix(ch_uhvdb_interproscan_tsv_gz)
    //     .mix(ch_uhvdb_card_tsv_gz)
    //     .mix(ch_uhvdb_vfdb_tsv_gz)
    //     .mix(ch_uhvdb_aaicluster_gani_tsv_gz)
    // UHVDB_CATNOHEADER(
    //     ch_catnoheader_input,
    //     "${params.output_dir}/uhvdb_${params.new_release_id}/"
    // )

    // //
    // // MODULE: Combine inputs having no header
    // //
    // ch_catheader_input = ch_uhvdb_seqhasher_tsv_gz
    //     .mix(ch_uhvdb_mapping_tsv_gz)
    //     .mix(ch_uhvdb_classify_tsv_gz)
    //     .mix(ch_uhvdb_hqfilter_tsv_gz)
    //     .mix(ch_uhvdb_hcfilter_tsv_gz)
    //     .mix(ch_uhvdb_genomovar_info_tsv_gz)
    //     .mix(ch_uhvdb_species_info_tsv_gz)
    //     .mix(ch_uhvdb_ictv_taxonomy_tsv_gz)
    //     .mix(ch_uhvdb_phist_tsv_gz)
    //     .mix(ch_uhvdb_phisthost_tsv_gz)
    //     .mix(ch_uhvdb_crispr_tsv_gz)
    //     .mix(ch_uhvdb_crisprhost_tsv_gz)
    //     .mix(ch_uhvdb_proteinhash_tsv_gz)
    //     .mix(ch_uhvdb_bakta_tsv_gz)
    //     // .mix(ch_uhvdb_defensefinder_tsv_gz)
    //     .mix(ch_uhvdb_pharokka_tsv_gz)
    //     .mix(ch_uhvdb_phold_tsv_gz)
    //     .mix(ch_uhvdb_empathi_csv_gz)
    //     .mix(ch_uhvdb_lifestyle_tsv_gz)
    //     .mix(ch_uhvdb_aaicluster_tsv_gz)
    // UHVDB_CATHEADER(
    //     ch_catheader_input,
    //     "${params.output_dir}/uhvdb_${params.new_release_id}/"
    // )
}

