process UHVDB_REFERENCEACTIVITY {
    tag "${meta.id}"
    label 'process_single'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/951a421e393d27a43650e0d55d6a1ae37ad4ce9f2124b14e29fce46853b6ac5c/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-a7bc37d3e43f08de_1?_gl=1*1rk09ym*_gcl_au*MTI1MzgxOTA5MC4xNzY4MjM1MzM1
    
    input:
    tuple val(meta), path(tsv_gz)
    path(uhvdb_metadata_tsv_gz)
    val(publish_dir)

    output:
    tuple val(meta), path("${meta.id}_reference_activity.tsv.gz")   , emit: tsv_gz
    path ".command.log"                                             , emit: log
    path ".command.sh"                                              , emit: script

    script:
    """
    ### Calculate reference activity tier
    uhvdb_reference_activity.py \\
        --uhvdb_metadata ${uhvdb_metadata_tsv_gz} \\
        --sylph_profile ${tsv_gz} \\
        --coverm_contig ${coverm_contig_tsv_gz} \\
        --output_reference_activity ${meta.id}_reference_activity.tsv

    ### Compress
    gzip ${meta.id}_reference_activity.tsv
    """
}
