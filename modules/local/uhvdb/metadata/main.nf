process UHVDB_METADATA {
    tag "${params.new_release_id} metadata"
    label 'process_super_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/61/617540367041ac8d4ce6b0b0937228c2fd3a0f321f525b95e4c6b60c65640054/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-c83dd04226977ff1_1?_gl=1*1idcsxj*_gcl_au*MTYxODc3ODU3Ni4xNzc3NDA2MTUz
    storeDir "${params.output_dir}/uhvdb_${params.new_release_id}/"

    input:
    tuple val(meta1), path(uhvdb_seqhasher_tsv_gz)
    tuple val(meta2), path(uhvdb_mapping_tsv_gz)
    tuple val(meta3), path(uhvdb_classify_tsv_gz)
    tuple val(meta4), path(uhvdb_hqfilter_tsv_gz)
    tuple val(meta5), path(uhvdb_hcfilter_tsv_gz)
    tuple val(meta6), path(uhvdb_genomovar_info_tsv_gz)
    tuple val(meta7), path(uhvdb_species_info_tsv_gz)
    tuple val(meta8), path(uhvdb_aaicluster_tsv_gz)
    tuple val(meta9), path(uhvdb_taxonomy_tsv_gz)
    tuple val(meta10), path(uhvdb_crisprhost_tsv_gz)
    tuple val(meta11), path(uhvdb_phisthost_tsv_gz)
    tuple val(meta12), path(uhvdb_lifestyle_tsv_gz)
    tuple val(meta13), path(uhvdb_proteinhash_tsv_gz)
    tuple val(meta14), path(uhvdb_protein_faa_gz)
    tuple val(meta15), path(uhvdb_bakta_tsv_gz)
    tuple val(meta16), path(uhvdb_foldseek_tsv_gz)
    tuple val(meta17), path(uhvdb_interproscan_tsv_gz)
    tuple val(meta18), path(uhvdb_card_tsv_gz)
    tuple val(meta19), path(uhvdb_vfdb_tsv_gz)
    tuple val(meta20), path(uhvdb_pharokka_tsv_gz)
    tuple val(meta21), path(uhvdb_phold_tsv_gz)
    tuple val(meta22), path(uhvdb_empathi_csv_gz)
    path(uhvdb_metadata_tsv_gz, stageAs: "uhvdb_old_metadata.tsv.gz")
    path(uhvdb_protein_annotations_tsv_gz, stageAs: "uhvdb_old_protein_annotations.tsv.gz")

    output:
    path("uhvdb_metadata.tsv.gz")               , emit: tsv_gz
    path("uhvdb_protein_annotations.tsv.gz")    , emit: protein_annotations_tsv_gz

    script:
    def uhvdb_metadata = uhvdb_metadata_tsv_gz.size() > 0 ? "--uhvdb-metadata ${uhvdb_metadata_tsv_gz}" : ""
    def uhvdb_protein_annotations = uhvdb_protein_annotations_tsv_gz.size() > 0 ? "--uhvdb-protein-annotations ${uhvdb_protein_annotations_tsv_gz}" : ""
    """
    ### Build metadata TSV
    uhvdb_build_metadata.py \\
        --input-dir ./ \\
        --output-metadata uhvdb_metadata.tsv \\
        --output-protein-annotations uhvdb_protein_annotations.tsv \\
        ${uhvdb_metadata} \\
        ${uhvdb_protein_annotations}

    ### Compress metadata TSV
    gzip uhvdb_metadata.tsv
    gzip uhvdb_protein_annotations.tsv
    """
}
