/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCITONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
def rmEmptyTsvs(ch_tsvs) {
    def ch_nonempty_tsvs = ch_tsvs
        .filter { _meta, tsv ->
            try {
                file(tsv).countLines( limit: 2 ) > 1
            } catch (java.util.zip.ZipException _e) {
                log.debug "[rmEmptyTsvss]: ${tsv} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (_EOFException) {
                log.debug "[rmEmptyTsvss]: ${tsv} has an EOFException, this is likely an empty gzipped file."
            }
        }
    return ch_nonempty_tsvs
}

// MODULES
include { COVERM_CONTIG             } from '../../../modules/local/coverm/contig'
include { INSTRAIN_COMPARE          } from '../../../modules/local/instrain/compare'
include { INSTRAIN_PROFILE          } from '../../../modules/local/instrain/profile'
include { SYLPH_PROFILE             } from '../../../modules/local/sylph/profile'
include { SYLPH_TAX                 } from '../../../modules/local/sylph/tax'
include { SYLPH_TAXDOWNLOAD         } from '../../../modules/local/sylph/taxdownload'
include { UHVDB_REFERENCEACTIVITY   } from '../../../modules/local/uhvdb/referenceactivity'


workflow REFERENCEANALYZE {

    take:
    ch_preprocessed_spring
    uhvdb_species_syldb
    hq_virus_fna_gz

    main:

    // create channel from bacterial sylph sketch
    ch_bac_syldb  = channel.fromPath("${params.bacterial_sylph_db}")
    ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz").first()

    //
    // MODULE: Download sylph-tax database
    //
    SYLPH_TAXDOWNLOAD(
        ch_uhvdb_metadata_tsv_gz
    )

    //
    // MODULE: Identify contained genomes with sylph
    //
    SYLPH_PROFILE(
        ch_preprocessed_spring,
        uhvdb_species_syldb.first(),
        ch_bac_syldb.first()
    )

    //
    // MODULE: Run sylph-tax on sylph results
    //
    SYLPH_TAX(
        rmEmptyTsvs(SYLPH_PROFILE.out.tsv_gz),
        SYLPH_TAXDOWNLOAD.out.db,
        SYLPH_TAXDOWNLOAD.out.tsv_gz,
        "${params.bacterial_sylph_meta}"
    )

    //
    // MODULE: Align reads to contained genomes
    //
    COVERM_CONTIG(
        ch_preprocessed_spring
            .map { meta, spring -> [meta.id, meta, spring] }
            .combine(rmEmptyTsvs(SYLPH_PROFILE.out.tsv_gz).map { meta, tsv_gz -> [meta.id, tsv_gz] }, by:0)
            .map { _meta_id, meta, spring, tsv_gz -> [ meta, spring, tsv_gz] },
        hq_virus_fna_gz.first()
    )

    //
    // MODULE: Assign activity tier to each reference genome
    //
    UHVDB_REFERENCEACTIVITY(
        rmEmptyTsvs(SYLPH_TAX.out.tsv_gz).combine(rmEmptyTsvs(COVERM_CONTIG.out.tsv_gz), by:0),
        ch_uhvdb_metadata_tsv_gz,
        "${projectDir}/assets/models/phage_activity_model_full.joblib",
        "${projectDir}/assets/models/phage_model_metadata_full.joblib"
    )

    emit:
    coverm_tsv_gz = rmEmptyTsvs(COVERM_CONTIG.out.tsv_gz)
    sylph_tax_tsv_gz = rmEmptyTsvs(SYLPH_TAX.out.tsv_gz)
    activity_tsv_gz = UHVDB_REFERENCEACTIVITY.out.tsv_gz
}
