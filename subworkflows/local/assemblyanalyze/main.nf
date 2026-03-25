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

// MODULES
include { MVIRS             } from '../../../modules/local/mvirs'
include { PROPAGATE         } from '../../../modules/local/propagate'
include { VCLUST_NEW2ALL    } from '../../../modules/local/vclust/new2all'


workflow ASSEMBLYANALYZE {

    take:
    preprocessed_spring
    assembly_fna_gz
    classify_tsv_gz
    hqfilter_tsv_gz
    mq_plus_viruses_fna_gz
    species_reps_fna_gz

    main:

    //
    // MODULE: Identify OPR/SR phages with mVIRs
    //
    ch_mvirs_input = preprocessed_spring.map { meta, spring -> [ meta.id, meta, spring ] }
        .combine(rmEmptyFastAs(assembly_fna_gz).map { meta, fna_gz -> [ meta.id, fna_gz ] }, by:0)
        .map { _id, meta_spring, spring, fna_gz ->
            return [ meta_spring, spring, fna_gz ]
        }
    MVIRS(
        ch_mvirs_input,
        classify_tsv_gz.first()
    )

    //
    // MODULE: Identify prophages with an elevated VMR using Propagate
    //
    ch_propagate_input = preprocessed_spring.map { meta, spring -> [ meta.id, meta, spring ] }
        .combine(rmEmptyFastAs(MVIRS.out.virus_fna_gz).map { meta, fasta -> [ meta.id, fasta ] }, by:0)
        .map { _id, meta_spring, spring, fna_gz ->
            return [ meta_spring, spring, fna_gz ]
        }

    PROPAGATE(
        ch_propagate_input,
        classify_tsv_gz.first()
    )

    //
    // MODULE: Align assemblies to UHVDB to identify most similar hit
    //
    VCLUST_NEW2ALL(
        rmEmptyFastAs(mq_plus_viruses_fna_gz).combine(species_reps_fna_gz),
        0.7,
        0.6
    )

    // //
    // // MODULE: Assign activity score to each reference genome
    // //
    // ACTIVITYSCORE_ASSEMBLY(
    //     COVERM_CONTIG.out.tsv_gz.combine(INSTRAIN_PROFILE.out.profile, by:0)
    // )

    // emit:
    // coverm_tsv_gz            = COVERM_CONTIG.out.tsv_gz (for assembly-based analysis)
    // activity_score_tsv       = UHVDB_ACTIVITYSCORE.out.tsv (for assembly-based analysis)
}
