#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// PLUGINS
include { samplesheetToList } from 'plugin/nf-schema'

// FUNCTIONS
def validateInputSamplesheet (input) {
    def metas = input[1]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }
    // Check that multiple runs of the same sample are placed in the same group
    def grouping_ok = metas.collect{ meta -> meta.group }.unique().size == 1
    if (!grouping_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be placed into the same group: ${metas[0].id}")
    }
    // Check that multiple runs of the same sample are given different run ids
    def runs_ok   = metas.collect{ meta -> meta.run }.unique().size == metas.collect{ meta -> meta.run }.size
    if (!runs_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be given a different run id: ${metas[0].id}")
    }
}

def rmNonMultiFastAs(ch_fastas, min) {
    def ch_nonempty_fastas = ch_fastas
        .filter { _meta, fasta ->
            try {
                file(fasta).countFasta( limit: min ) > (min - 1)
            } catch (java.util.zip.ZipException _e) {
                log.debug "[rmNonMultiFastAs]: ${fasta} is not in GZIP format, this is likely because it was cleaned with --remove_intermediate_files"
                true
            } catch (_EOFException) {
                log.debug "[rmNonMultiFastAs]: ${fasta} has an EOFException, this is likely an empty gzipped file."
                false
            }
        }
    return ch_nonempty_fastas
}

// MODULES
include { UHVDB_DOWNLOAD           } from './modules/local/uhvdb/download'
include { SYLPH_SKETCH             } from './modules/local/sylph/sketch'

// SUBWORKFLOWS
include { AAICLUSTER                } from './subworkflows/local/aaicluster'
include { ASSEMBLE                  } from './subworkflows/local/assemble'
include { ASSEMBLYANALYZE           } from './subworkflows/local/assemblyanalyze'
include { ANICLUSTER                } from './subworkflows/local/anicluster'
include { CLASSIFY                  } from './subworkflows/local/classify'
include { CRISPRHOST                } from './subworkflows/local/crisprhost'
include { DATABASES                 } from './subworkflows/local/databases'
include { DEREPLICATE               } from './subworkflows/local/dereplicate'
include { FUNCTION                  } from './subworkflows/local/function'
include { HCFILTER                  } from './subworkflows/local/hcfilter'
include { HQFILTER                  } from './subworkflows/local/hqfilter'
include { IPHOP                     } from './subworkflows/local/iphop'
include { LIFESTYLE                 } from './subworkflows/local/lifestyle'
include { REFERENCEANALYZE          } from './subworkflows/local/referenceanalyze'
include { PREPROCESS                } from './subworkflows/local/preprocess'
include { PHISTHOST                 } from './subworkflows/local/phisthost'
include { TAXONOMY                  } from './subworkflows/local/taxonomy'
include { UPDATE                    } from './subworkflows/local/update'

// PIPELINE: UHVDB TOOLKIT
workflow {

    main:

    ch_input_fastqs_prefilt = channel.empty()
    ch_input_sra_prefilt    = channel.empty()
    ch_input_fastas         = channel.empty()

    // Load input samplesheet (--input)
    if (params.input) {
        ch_samplesheet = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
            .map { meta, fastq_1, fastq_2, _fna ->
                    meta.single_end = fastq_2 ? false : true
                    def no_fastq    = !fastq_1 && !fastq_2
                    if (meta.single_end) {
                        return [ meta, [ fastq_1 ] ]
                    } else if (!no_fastq) {
                        return [ meta, [ fastq_1, fastq_2 ] ]
                    } else {
                        return [ meta, [] ]
                    }
            }
            .multiMap { meta, fastqs ->
                fastqs: [ meta, fastqs ]
                sra:    [ meta, meta.acc ]
            }

        // validate samplesheet
        ch_samplesheet.fastqs
            .map { meta, fastq ->
                [ meta.id, meta, fastq ]
            }
            .groupTuple()
            .map { samplesheet -> validateInputSamplesheet(samplesheet) }

        ch_input_fastqs_prefilt = ch_input_fastqs_prefilt.mix(ch_samplesheet.fastqs)
        ch_input_sra_prefilt    = ch_input_sra_prefilt.mix(ch_samplesheet.sra)

        ch_input_fastas = ch_input_fastas.mix(
                channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
                .map { meta, _fastq_1, _fastq_2, fna ->
                    return [ meta, fna ]
                }
                .filter { _meta, fna -> fna[0] }
        )
    }

    // Load fastq input (--fastqs)
    if ( params.fastqs ) {
        ch_input_fastqs_prefilt = ch_input_fastqs_prefilt.mix(
            channel.fromFilePairs(params.fastqs, size:-1)
            .map { meta, fastq ->
                def meta_new = [:]
                meta_new.id           = meta
                meta_new.bioproject   = meta
                meta_new.group        = meta
                meta_new.single_end   = fastq.size() == 1 ? true : false
                meta_new.from_sra     = false
                if ( meta_new.single_end ) {
                    return [ meta_new, [ fastq[0] ] ]
                } else {
                    return [ meta_new, [ fastq[0], fastq[1] ] ]
                }
            }
        )
    }

    // Filter out empty fastq channels
    ch_input_fastqs = ch_input_fastqs_prefilt.filter { _meta, fastqs -> fastqs[0] }
    ch_input_sras   = ch_input_sra_prefilt.filter { _meta, sra -> sra[0] }
    
    
    // SUBWORKFLOW: PREPROCESS
    // Download and preprocess reads
    if ( params.run_assemble || params.run_reference_analyze || params.run_assembly_analyze || params.run_update || params.run_analyze ) {
        PREPROCESS(
            ch_input_fastqs,
            ch_input_sras
        )
        ch_preprocessed_spring = PREPROCESS.out.preprocessed_spring
    }

    // Load assembly inputs (--fnas)
    if ( params.fnas ) {
        ch_input_fastas = ch_input_fastas.mix(
            channel.fromPath(params.fnas)
            .map { fasta ->
                def meta    = [:]
                meta.id     = fasta.getBaseName()
                meta.group  = fasta.getBaseName()
                return [ meta, fasta ]
            }
        )
    }

    // 
    // SUBWORKFLOW: Assemble input reads
    //
    def lst_input_fasta_ids = []
    ch_input_fastas.map { meta, _fasta -> lst_input_fasta_ids.add(meta.id) }

    if ( params.run_assemble || params.run_assembly_analyze || params.run_update || params.run_analyze ) {
        ASSEMBLE(
            ch_preprocessed_spring.filter { meta, _spring -> !lst_input_fasta_ids.contains(meta.id) }
        )
        ch_assembly_fna_gz      = ASSEMBLE.out.assembly_fna_gz.map { meta, fna_gz -> meta.source_db = null; [ meta, fna_gz ] }
        ch_preprocessed_spring  = ASSEMBLE.out.reads_spring.mix(ch_preprocessed_spring.filter { meta, _spring -> lst_input_fasta_ids.contains(meta.id) } )
    } else {
        ch_assembly_fna_gz = channel.empty()
    }

    if (
        file("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz").exists() &&
        file("${params.uhvdb_dir}/uhvdb_unique_reps.fna.gz").exists()
    ) {
        ch_uhvdb_metadata_tsv_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_metadata.tsv.gz")
        ch_uhvdb_unique_fna_gz = channel.fromPath("${params.uhvdb_dir}/uhvdb_unique_reps.fna.gz")
    } else {
        //
        // MODULE: Download UHVDB database
        //
        UHVDB_DOWNLOAD()
        ch_uhvdb_metadata_tsv_gz = UHVDB_DOWNLOAD.out.metadata_tsv_gz
        ch_uhvdb_unique_fna_gz = UHVDB_DOWNLOAD.out.unique_reps_fna_gz
    }
    

    //
    // SUBWORKFLOW: Download geNomad and CheckV databases
    //
    DATABASES()

    //
    // SUBWORKFLOW: Run geNomad, CheckV, viralVerify and UHVDB's virus filter to retain MQ+ viruses
    //
    if ( params.run_classify || params.run_update || params.run_assembly_analyze || params.run_analyze ) {
        CLASSIFY(
            ch_input_fastas.mix(ch_assembly_fna_gz),
            DATABASES.out.genomad_db,
            DATABASES.out.checkv_db
        )
        ch_mq_viruses_fna_gz    = CLASSIFY.out.mq_viruses_fna_gz
        ch_classify_tsv_gz      = CLASSIFY.out.classify_tsv_gz
        ch_sample_classify_tsv_gz = CLASSIFY.out.sample_classify_tsv_gz
    } else {
        ch_mq_viruses_fna_gz    = ch_input_fastas.mix(ch_assembly_fna_gz)
        ch_classify_tsv_gz      = channel.empty()
        ch_sample_classify_tsv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Update CheckV's database w/DTRs, re-run checkv on MQ+ viruses, filter to retain HQ+ viruses
    //
    if ( params.run_hqfilter || params.run_update ) {
        HQFILTER(
            ch_mq_viruses_fna_gz,
            ch_classify_tsv_gz,
            DATABASES.out.checkv_db
        )
        ch_hq_virus_fna_gz = HQFILTER.out.hq_viruses_fna_gz
        ch_hqfilter_tsv_gz = HQFILTER.out.hqfilter_tsv_gz
    } else {
        ch_hq_virus_fna_gz = ch_mq_viruses_fna_gz
        ch_hqfilter_tsv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Identify virus/plasmid hallmarks in uncertain viruses
    //
    if ( params.run_hcfilter || params.run_update ) {
        HCFILTER(
            ch_hq_virus_fna_gz,
            ch_classify_tsv_gz
        )
        ch_hq_hc_viruses_fna_gz    = HCFILTER.out.hq_hc_viruses_fna_gz
        ch_hcfilter_tsv_gz         = HCFILTER.out.hcfilter_tsv_gz
    } else {
        ch_hq_hc_viruses_fna_gz    = ch_hq_virus_fna_gz
        ch_hcfilter_tsv_gz         = channel.empty()
    }

    //
    // SUBWORKFLOW: Dereplicate HQ HC viruses using sequence hash (unique) and 99.5% ANI (genomovars)
    // 
    if ( params.run_dereplicate || params.run_update ) {
        DEREPLICATE(
            ch_hq_hc_viruses_fna_gz,
            ch_classify_tsv_gz,
            ch_hqfilter_tsv_gz,
            HCFILTER.out.hcfilter_tsv_gz
        )
        ch_seqhasher_tsv_gz             = DEREPLICATE.out.seqhasher_tsv_gz
        ch_mapping_tsv_gz               = DEREPLICATE.out.mapping_tsv_gz
        ch_all_unique_fna_gz            = DEREPLICATE.out.all_unique_fna_gz
        ch_new_classify_tsv_gz          = DEREPLICATE.out.new_classify_tsv_gz
        ch_new_hqfilter_tsv_gz          = DEREPLICATE.out.new_hqfilter_tsv_gz
        ch_new_hcfilter_tsv_gz          = DEREPLICATE.out.new_hcfilter_tsv_gz
        ch_genomovars_gani_tsv_gz       = DEREPLICATE.out.genomovars_gani_tsv_gz
        ch_genomovars_info_tsv_gz       = DEREPLICATE.out.genomovars_info_tsv_gz
        ch_genomovar_new_reps_fna_gz    = DEREPLICATE.out.genomovar_new_reps_fna_gz
        ch_genomovar_old_reps_fna_gz    = DEREPLICATE.out.genomovar_old_reps_fna_gz
    } else {
        ch_seqhasher_tsv_gz             = channel.empty()
        ch_mapping_tsv_gz               = channel.empty()
        ch_all_unique_fna_gz            = channel.empty()
        ch_new_classify_tsv_gz          = channel.empty()
        ch_new_hqfilter_tsv_gz          = channel.empty()
        ch_new_hcfilter_tsv_gz          = channel.empty()
        ch_genomovars_gani_tsv_gz       = channel.empty()
        ch_genomovars_info_tsv_gz       = channel.empty()
        ch_genomovar_new_reps_fna_gz    = ch_hq_hc_viruses_fna_gz
        ch_genomovar_old_reps_fna_gz    = channel.empty()
    }


    //
    // SUBWORKFLOW: Cluster HQ HC genomovar reps into ANI species clusters
    //
    if ( params.run_anicluster || params.run_update ) {
        ANICLUSTER(
            ch_genomovar_new_reps_fna_gz.map { _meta, fna_gz -> [ [ id: 'species' ], fna_gz ] },
            ch_genomovar_old_reps_fna_gz.map { _meta, fna_gz -> [ fna_gz ] },
            ch_new_classify_tsv_gz,
            DEREPLICATE.out.new_hqfilter_tsv_gz,
            'species'
        )
        ch_ani_gani_tsv_gz = ANICLUSTER.out.gani_tsv_gz
        ch_ani_cluster_info_tsv_gz = ANICLUSTER.out.cluster_info_tsv_gz
        ch_ani_new_reps_fna_gz = ANICLUSTER.out.new_reps_fna_gz
        ch_ani_old_reps_fna_gz = ANICLUSTER.out.old_reps_fna_gz
    } else {
        ch_ani_gani_tsv_gz = channel.empty()
        ch_ani_cluster_info_tsv_gz = channel.empty()
        ch_ani_new_reps_fna_gz = ch_genomovar_new_reps_fna_gz
        ch_ani_old_reps_fna_gz = channel.empty()
    }


    // 
    // SUBWORKFLOW: Cluster ANI species reps into AAI clusters
    // 
    if ( params.run_aaicluster || params.run_update ) {
        AAICLUSTER(
            ANICLUSTER.out.new_reps_fna_gz,
            ANICLUSTER.out.old_reps_fna_gz
        )
        ch_aai_normscore_tsv_gz = AAICLUSTER.out.normscore_tsv_gz
        ch_aai_clusters_tsv_gz  = AAICLUSTER.out.clusters_tsv_gz
    } else {
        ch_aai_normscore_tsv_gz = channel.empty()
        ch_aai_clusters_tsv_gz  = channel.empty()
    }


    // 
    // SUBWORKFLOW: Align to ICTV references and assign taxonomy
    //
    if ( params.run_taxonomy || params.run_update ) {
        TAXONOMY(
            ch_genomovar_new_reps_fna_gz,
            ch_new_classify_tsv_gz,
            params.vmr_url
        )
        ch_taxonomy_tsv_gz = TAXONOMY.out.taxonomy_tsv_gz
        ch_ictv_hits_tsv_gz = TAXONOMY.out.ictv_hits_tsv_gz
    } else {
        ch_taxonomy_tsv_gz = channel.empty()
        ch_ictv_hits_tsv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Identify viruses containing in UHBDB genomes using PHIST
    //
    if ( params.run_phist || params.run_update ) {
        PHISTHOST(
            ch_genomovar_new_reps_fna_gz
        )
        ch_phist_tsv_gz = PHISTHOST.out.phist_tsv_gz
        ch_phisthost_tsv_gz = PHISTHOST.out.phisthost_tsv_gz
    } else {
        ch_phist_tsv_gz = channel.empty()
        ch_phisthost_tsv_gz = channel.empty()
    }

    // 
    // SUBWORKFLOW: Align CRISPR spacesr to UHVDB genomes
    //
    if ( params.run_crisprhost || params.run_update ) {
        CRISPRHOST(
            ch_genomovar_new_reps_fna_gz
        )
        ch_crispr_tsv_gz = CRISPRHOST.out.crispr_tsv_gz
        ch_crisprhost_tsv_gz = CRISPRHOST.out.crisprhost_tsv_gz
    } else {
        ch_crispr_tsv_gz = channel.empty()
        ch_crisprhost_tsv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Predict proteins and align to UniProt, CARD, VFDB, DefenseFinder, PHROGs, and Empathi
    //
    if ( params.run_function || params.run_update ) {
        FUNCTION(
            ch_genomovar_new_reps_fna_gz
        )
        ch_protein2hash_tsv_gz = FUNCTION.out.protein2hash_tsv_gz
        ch_protein_faa_gz = FUNCTION.out.protein_faa_gz
        ch_bakta_tsv_gz = FUNCTION.out.bakta_tsv_gz
        ch_foldseek_tsv_gz = FUNCTION.out.foldseek_tsv_gz
        ch_interproscan_tsv_gz = FUNCTION.out.interproscan_tsv_gz
        ch_card_tsv_gz = FUNCTION.out.card_tsv_gz
        ch_vfdb_tsv_gz = FUNCTION.out.vfdb_tsv_gz
        // ch_defensefinder_tsv_gz = FUNCTION.out.defensefinder_tsv_gz
        ch_pharokka_tsv_gz = FUNCTION.out.pharokka_tsv_gz
        ch_phold_tsv_gz = FUNCTION.out.phold_tsv_gz
        ch_empathi_csv_gz = FUNCTION.out.empathi_csv_gz
    } else {
        ch_protein2hash_tsv_gz = channel.empty()
        ch_protein_faa_gz = channel.empty()
        ch_bakta_tsv_gz = channel.empty()
        ch_foldseek_tsv_gz = channel.empty()
        ch_interproscan_tsv_gz = channel.empty()
        ch_card_tsv_gz = channel.empty()
        ch_vfdb_tsv_gz = channel.empty()
        // ch_defensefinder_tsv_gz = channel.empty()
        ch_pharokka_tsv_gz = channel.empty()
        ch_phold_tsv_gz = channel.empty()
        ch_empathi_csv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Assign lifestyle to HQ HC genomovar reps based on BACPHLIP, PHROGs, and Empathi categories
    //
    if ( params.run_lifestyle ) { //|| params.run_update ) {
        LIFESTYLE(
            ch_genomovar_new_reps_fna_gz,
            ch_new_classify_tsv_gz,
            ch_pharokka_tsv_gz,
            ch_phold_tsv_gz,
            ch_empathi_csv_gz,
            ch_protein2hash_tsv_gz,
        )
        ch_lifestyle_tsv_gz = LIFESTYLE.out.lifestyle_tsv_gz
    } else {
        ch_lifestyle_tsv_gz = channel.empty()
    }

    //
    // SUBWORKFLOW: Create a new release for UHVDB using pipeline outputs
    //
    if ( params.run_update ) {
        UPDATE(
            ch_seqhasher_tsv_gz,
            ch_mapping_tsv_gz,
            ch_new_classify_tsv_gz,
            ch_new_hqfilter_tsv_gz,
            ch_new_hcfilter_tsv_gz,
            ch_genomovars_gani_tsv_gz,
            ch_genomovars_info_tsv_gz,
            ch_ani_gani_tsv_gz,
            ch_ani_cluster_info_tsv_gz,
            ch_taxonomy_tsv_gz,
            ch_phisthost_tsv_gz,
            ch_crisprhost_tsv_gz,
            ch_protein2hash_tsv_gz,
            ch_protein_faa_gz,
            ch_bakta_tsv_gz,
            ch_foldseek_tsv_gz,
            ch_interproscan_tsv_gz,
            ch_card_tsv_gz,
            ch_vfdb_tsv_gz,
            // ch_defensefinder_tsv_gz,
            ch_pharokka_tsv_gz,
            ch_phold_tsv_gz,
            ch_empathi_csv_gz,
            ch_lifestyle_tsv_gz,
            ch_aai_normscore_tsv_gz,
            ch_aai_clusters_tsv_gz
        )
    }

    
    if ( params.run_reference_analyze || params.run_assembly_analyze || params.run_analyze ) {
        //
        // MODULE: Build UHVDB species reps sketch
        //
        SYLPH_SKETCH(
            ch_uhvdb_metadata_tsv_gz,
            ch_uhvdb_unique_fna_gz
        )

        //
        // SUBWORKFLOW: Align reads to species reps and calculate reference-based activity score
        //
        REFERENCEANALYZE(
            ch_preprocessed_spring,
            SYLPH_SKETCH.out.syldb,
            SYLPH_SKETCH.out.fna_gz
        )
    }

    //
    // SUBWORKFLOW: Align reads to sample-specific assemblies and calculate assembly-based activity score
    //
    if ( params.run_assembly_analyze || params.run_analyze ) {
        ASSEMBLYANALYZE(
            ch_preprocessed_spring,
            ch_input_fastas.mix(ch_assembly_fna_gz),
            ch_sample_classify_tsv_gz,
            ch_mq_viruses_fna_gz,
            SYLPH_SKETCH.out.fna_gz,
            REFERENCEANALYZE.out.coverm_tsv_gz,
            REFERENCEANALYZE.out.sylph_tax_tsv_gz,
            REFERENCEANALYZE.out.activity_tsv_gz
        )
    }
}
