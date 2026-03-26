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
include { SEQHASHER                 } from '../../../modules/local/seqhasher'
include { UHVDB_CATHEADER           } from '../../../modules/local/uhvdb/catheader'
include { UHVDB_CATNOHEADER         } from '../../../modules/local/uhvdb/catnoheader'
include { UHVDB_RENAME              } from '../../../modules/local/uhvdb/rename'
include { UHVDB_CLASSIFYRENAME      } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_CLASSIFYRENAME as UHVDB_HQFILTERRENAME  } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_CLASSIFYRENAME as UHVDB_HCFILTERRENAME  } from '../../../modules/local/uhvdb/classifyrename'
include { UHVDB_UNIQUEHASH          } from '../../../modules/local/uhvdb/uniquehash'

// SUBWORKFLOWS
include { ANICLUSTER                } from '../../../subworkflows/local/anicluster/main.nf'

workflow DEREPLICATE {

    take:
    hq_hc_viruses_fna_gz
    classify_tsv_gz
    hqfilter_tsv_gz
    hcfilter_tsv_gz

    main:

    if ( !file("${params.uhvdb_dir}/uhvdb_seqhasher.tsv.gz").exists() ) {
        ch_uhvdb_seqhasher_tsv_gz = channel.of([])
    } else {
        ch_uhvdb_seqhasher_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_seqhasher.tsv.gz")
    }

    if ( !file("${params.uhvdb_dir}/uhvdb_unique_reps.fna.gz").exists() ) {
        ch_uhvdb_unique_fna_gz = channel.of([])
    } else {
        ch_uhvdb_unique_fna_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_unique_reps.fna.gz")
            .map { fna_gz -> [ fna_gz ] }
    }

    // Check if final output files already exist, and if so, skip the workflow
    def seqhasher_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/hq_hc_viruses_seqhasher.tsv.gz"
    def mapping_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/new_hq_hc_viruses_mapping.tsv.gz"
    def new_unique_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/new_hq_hc_viruses.fna.gz"
    def all_unique_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/hq_hc_viruses.fna.gz"
    def new_classify_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/new_uhvdb_classify.tsv.gz"
    def new_hqfilter_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/new_uhvdb_hqfilter.tsv.gz"
    def new_hcfilter_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/new_uhvdb_hcfilter.tsv.gz"
    def genomovar_new_reps_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/genomovars_cluster/new_hq_hc_genomovars_reps.fna.gz"
    def genomovar_old_reps_fna_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/genomovars_cluster/old_hq_hc_genomovars_reps.fna.gz"
    def genomovars_gani_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/genomovars_cluster/hq_hc_genomovars_gani.tsv.gz"
    def genomovars_info_tsv_gz_path = "${params.output_dir}/${params.new_release_id}_outputs/genomovars_cluster/hq_hc_genomovars_info.tsv.gz"

    if (
        file(seqhasher_tsv_gz_path).exists() &&
        file(mapping_tsv_gz_path).exists() &&
        file(new_unique_fna_gz_path).exists() &&
        file(all_unique_fna_gz_path).exists() &&
        file(new_classify_tsv_gz_path).exists() &&
        file(new_hqfilter_tsv_gz_path).exists() &&
        file(new_hcfilter_tsv_gz_path).exists() &&
        file(genomovar_new_reps_fna_gz_path).exists() &&
        // file(genomovar_old_reps_fna_gz_path).exists() &&
        file(genomovars_gani_tsv_gz_path).exists() &&
        file(genomovars_info_tsv_gz_path).exists()
    ) {
        log.warn "Output files already exist. Skipping DEREPLICATE workflow."
    
        ch_seqhasher_tsv_gz     = channel.fromPath(seqhasher_tsv_gz_path).map { tsv_gz -> [ [ id:"new_hq_hc_viruses" ], tsv_gz ] }
        ch_mapping_tsv_gz       = channel.fromPath(mapping_tsv_gz_path).map { tsv_gz -> [ [ id:"new_hq_hc_viruses" ], tsv_gz ] }
        ch_new_unique_fna_gz   = channel.fromPath(new_unique_fna_gz_path).map { fna_gz -> [ [ id:"new_hq_hc_viruses" ], fna_gz ] }
        ch_all_unique_fna_gz   = channel.fromPath(all_unique_fna_gz_path).map { fna_gz -> [ [ id:"new_hq_hc_viruses" ], fna_gz ] }
        ch_new_classify_tsv_gz = channel.fromPath(new_classify_tsv_gz_path).map { tsv_gz -> [ [ id:"new_uhvdb_classify" ], tsv_gz ] }
        ch_new_hqfilter_tsv_gz = channel.fromPath(new_hqfilter_tsv_gz_path).map { tsv_gz -> [ [ id:"new_uhvdb_hqfilter" ], tsv_gz ] }
        ch_new_hcfilter_tsv_gz = channel.fromPath(new_hcfilter_tsv_gz_path).map { tsv_gz -> [ [ id:"new_uhvdb_hcfilter" ], tsv_gz ] }
        ch_genomovar_new_reps_fna_gz = channel.fromPath(genomovar_new_reps_fna_gz_path).map { fna_gz -> [ [ id:"hq_hc_genomovars" ], fna_gz ] }
        ch_genomovar_old_reps_fna_gz = channel.fromPath(genomovar_old_reps_fna_gz_path).map { fna_gz -> [ [ id:"hq_hc_genomovars" ], fna_gz ] }
        ch_genomovars_gani_tsv_gz = channel.fromPath(genomovars_gani_tsv_gz_path).map { tsv_gz -> [ [ id:"hq_hc_genomovars_gani" ], tsv_gz ] }
        ch_genomovars_info_tsv_gz = channel.fromPath(genomovars_info_tsv_gz_path).map { tsv_gz -> [ [ id:"hq_hc_genomovars" ], tsv_gz ] }
    } else {

        //
        // MODULE: Trim DTRs and compute sequence hashes
        //
        SEQHASHER(
            hq_hc_viruses_fna_gz,
            false
        )

        //
        // MODULE: Combine new + old sequence hashes and identify new, unique sequences
        //

        ch_unique_input = SEQHASHER.out.tsv_gz
            .map { _meta, tsv_gz -> [ tsv_gz ] }
            .collect()
            .map { tsv_gzs -> [ [ id:'new_hq_hc_viruses' ], tsv_gzs ] }
        UHVDB_UNIQUEHASH(
            ch_unique_input,
            ch_uhvdb_seqhasher_tsv_gz,
            "${params.output_dir}/${params.new_release_id}_outputs/dereplicate/"
        )

        //
        // MODULE: Rename unique HQ HC viruses with UHVDB IDs and combine with old HQ HC viruses
        //
        ch_rename_input = UHVDB_UNIQUEHASH.out.fna_gz
        UHVDB_RENAME(
            ch_rename_input,
            ch_uhvdb_unique_fna_gz,
            "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
        )

        //
        // MODULE: Rename IDs in classify/hqfilter/hcfilter TSVs to match renamed HQ HC viruses
        //
        UHVDB_CLASSIFYRENAME(
            classify_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_classify' ], tsv_gz ] },
            UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
            "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
        )

        UHVDB_HQFILTERRENAME(
            hqfilter_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_hqfilter' ], tsv_gz ] },
            UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
            "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
        )

        UHVDB_HCFILTERRENAME(
            hcfilter_tsv_gz.map { _meta, tsv_gz -> [ [ id: 'new_uhvdb_hcfilter' ], tsv_gz ] },
            UHVDB_RENAME.out.tsv_gz.map { _meta, tsv_gz -> return tsv_gz },
            "${params.output_dir}/${params.new_release_id}_outputs/dereplicate"
        )

        //
        // SUBWORKFLOW: Cluster HQ HC viruses into genomovars based on 99.5% ANI
        //
        ANICLUSTER(
            UHVDB_RENAME.out.new_fna_gz.map { _meta, fna_gz -> [ [ id: 'new_hq_hc_genomovars' ], fna_gz ] },
            UHVDB_CLASSIFYRENAME.out.tsv_gz,
            UHVDB_HQFILTERRENAME.out.tsv_gz,
            'genomovars'
        )

        ch_seqhasher_tsv_gz    = UHVDB_UNIQUEHASH.out.tsv_gz
        ch_mapping_tsv_gz      = UHVDB_RENAME.out.tsv_gz
        ch_new_unique_fna_gz   = UHVDB_RENAME.out.new_fna_gz
        ch_all_unique_fna_gz   = UHVDB_RENAME.out.all_fna_gz
        ch_new_classify_tsv_gz = UHVDB_CLASSIFYRENAME.out.tsv_gz
        ch_new_hqfilter_tsv_gz = UHVDB_HQFILTERRENAME.out.tsv_gz
        ch_new_hcfilter_tsv_gz = UHVDB_HCFILTERRENAME.out.tsv_gz
        ch_genomovar_new_reps_fna_gz = ANICLUSTER.out.new_reps_fna_gz
        ch_genomovar_old_reps_fna_gz = ANICLUSTER.out.old_reps_fna_gz
        ch_genomovars_gani_tsv_gz = ANICLUSTER.out.gani_tsv_gz
        ch_genomovars_info_tsv_gz = ANICLUSTER.out.cluster_info_tsv_gz
    }

    emit:
    seqhasher_tsv_gz            = ch_seqhasher_tsv_gz
    mapping_tsv_gz              = ch_mapping_tsv_gz
    new_unique_fna_gz           = ch_new_unique_fna_gz
    all_unique_fna_gz           = ch_all_unique_fna_gz
    new_classify_tsv_gz         = ch_new_classify_tsv_gz
    new_hqfilter_tsv_gz         = ch_new_hqfilter_tsv_gz
    new_hcfilter_tsv_gz         = ch_new_hcfilter_tsv_gz
    genomovar_new_reps_fna_gz   = ch_genomovar_new_reps_fna_gz
    genomovar_old_reps_fna_gz   = ch_genomovar_old_reps_fna_gz
    genomovars_gani_tsv_gz      = ch_genomovars_gani_tsv_gz
    genomovars_info_tsv_gz      = ch_genomovars_info_tsv_gz
}
