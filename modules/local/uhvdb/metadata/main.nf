process UHVDB_METADATA {
    tag "${params.new_release_id} metadata"
    label 'process_super_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/951a421e393d27a43650e0d55d6a1ae37ad4ce9f2124b14e29fce46853b6ac5c/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-a7bc37d3e43f08de_1?_gl=1*1rk09ym*_gcl_au*MTI1MzgxOTA5MC4xNzY4MjM1MzM1

    input:
    path(uhvdb_seqhasher_tsv_gz)
    path(uhvdb_mapping_tsv_gz)
    path(uhvdb_classify_tsv_gz)
    path(uhvdb_hqfilter_tsv_gz)
    path(uhvdb_hcfilter_tsv_gz)
    path(uhvdb_genomovar_info_tsv_gz)
    path(uhvdb_species_info_tsv_gz)
    path(uhvdb_aaicluster_tsv_gz)
    path(uhvdb_taxonomy_tsv_gz)
    path(uhvdb_crisprhost_tsv_gz)
    path(uhvdb_phisthost_tsv_gz)
    path(uhvdb_lifestyle_tsv_gz)
    path(uhvdb_proteinhash_tsv_gz)
    path(uhvdb_protein_faa_gz)
    path(uhvdb_bakta_tsv_gz)
    path(uhvdb_foldseek_tsv_gz)
    path(uhvdb_interproscan_tsv_gz)
    path(uhvdb_card_tsv_gz)
    path(uhvdb_vfdb_tsv_gz)
    path(uhvdb_pharokka_tsv_gz)
    path(uhvdb_phold_tsv_gz)
    path(uhvdb_empathi_csv_gz)

    output:
    path("uhvdb_metadata.tsv.gz")               , emit: tsv_gz
    path("uhvdb_protein_annotations.tsv.gz")    , emit: protein_annotations_tsv_gz
    path ".command.log"                         , emit: log
    path ".command.sh"                          , emit: script

    script:
    """
    ### Build metadata TSV
    uhvdb_build_metadata.py \\
        --input-dir ./ \\
        --output-metadata uhvdb_metadata.tsv.gz \\
        --output-protein-annotations uhvdb_protein_annotations.tsv.gz
    """
}
