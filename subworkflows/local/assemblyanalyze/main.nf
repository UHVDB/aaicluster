/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCITONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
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
include { MVIRS                     } from '../../../modules/local/mvirs'
include { PROPAGATE                 } from '../../../modules/local/propagate'
include { VCLUST_NEW2ALL            } from '../../../modules/local/vclust/new2all'
include { UHVDB_ASSEMBLYACTIVITY    } from '../../../modules/local/uhvdb/assemblyactivity'


workflow ASSEMBLYANALYZE {

    take:
    preprocessed_spring
    assembly_fna_gz
    sample_classify_tsv_gz
    mq_plus_viruses_fna_gz
    species_reps_fna_gz
    coverm_tsv_gz
    sylph_tax_tsv_gz
    reference_activity_tsv_gz

    main:

    ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz").first()

    //
    // MODULE: Identify OPR/SR phages with mVIRs
    //
    ch_mvirs_input = preprocessed_spring.map { meta, spring -> [ meta.id, meta, spring ] }
        .combine(rmEmptyFastAs(assembly_fna_gz).map { meta, fna_gz -> [ meta.id, fna_gz ] }, by:0)
        .combine(sample_classify_tsv_gz.map { meta, tsv_gz -> [ meta.id, tsv_gz ] }, by:0)
        .map { _id, meta_spring, spring, fna_gz, tsv_gz ->
            return [ meta_spring, spring, fna_gz, tsv_gz ]
        }
    MVIRS(
        ch_mvirs_input
    )

    //
    // MODULE: Identify prophages with an elevated VMR using Propagate
    //
    ch_propagate_input = preprocessed_spring.map { meta, spring -> [ meta.id, meta, spring ] }
        .combine(rmEmptyFastAs(MVIRS.out.virus_fna_gz).map { meta, fasta -> [ meta.id, fasta ] }, by:0)
        .combine(sample_classify_tsv_gz.map { meta, tsv_gz -> [ meta.id, tsv_gz ] }, by:0)
        .map { _id, meta_spring, spring, fna_gz, tsv_gz ->
            return [ meta_spring, spring, fna_gz, tsv_gz ]
        }
    PROPAGATE(
        ch_propagate_input
    )

    //
    // MODULE: Align assemblies to UHVDB to identify most similar hit
    //
    VCLUST_NEW2ALL(
        rmEmptyFastAs(mq_plus_viruses_fna_gz).combine(species_reps_fna_gz),
        0.7,
        0.2
    )

    //
    // MODULE: Assign activity score to each reference genome
    //
    ch_sample_classify_tsv_gz = preprocessed_spring.map { meta, spring -> [ meta.id, meta, spring ] }
        .combine(sample_classify_tsv_gz.map { meta, tsv_gz -> [ meta.id, tsv_gz ] }, by:0)
        .map { _id, meta_spring, _spring, tsv_gz ->
            return [ meta_spring, tsv_gz ]
        }
    UHVDB_ASSEMBLYACTIVITY(
        rmEmptyTsvs(coverm_tsv_gz)
            .combine(rmEmptyTsvs(sylph_tax_tsv_gz), by:0)
            .combine(rmEmptyTsvs(reference_activity_tsv_gz), by:0)
            .combine(MVIRS.out.mvirs_fasta_gz, by:0)
            .combine(PROPAGATE.out.tsv_gz, by:0)
            .combine(ch_sample_classify_tsv_gz, by:0),
        VCLUST_NEW2ALL.out.ani_tsv_gz.map { _meta, tsv_gz -> tsv_gz }.first(),
        ch_uhvdb_metadata_tsv_gz,
        "${projectDir}/assets/models/phage_activity_model_assembly.joblib",
        "${projectDir}/assets/models/phage_model_metadata_assembly.joblib"
    )
}
