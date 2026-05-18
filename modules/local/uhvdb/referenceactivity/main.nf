process UHVDB_REFERENCEACTIVITY {
    tag "${meta.id}"
    label 'process_single'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/04/040ad58d7a1cf2edfcaeedec400586068287ec5a76ffd3b80e452582e45e611d/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-8abb63da8ae01e4b_1?_gl=1*4ihtxa*_gcl_au*MTYxODc3ODU3Ni4xNzc3NDA2MTUz
    storeDir "${params.output_dir}/uhvdb/reference-activity/${meta.id}"
    
    input:
    tuple val(meta), path(sylph_tax_tsv_gz), path(coverm_tsv_gz)
    path(uhvdb_metadata_tsv_gz)
    path(model_path)
    path(metadata_path)

    output:
    tuple val(meta), path("${meta.id}_reference_activity.tsv.gz")   , emit: tsv_gz
    path ".command.log"                                             , emit: log
    path ".command.sh"                                              , emit: script

    script:
    """
    ### Calculate reference activity tier
    uhvdb_reference_activity.py \\
        --uhvdb_metadata ${uhvdb_metadata_tsv_gz} \\
        --coverm ${coverm_tsv_gz} \\
        --sylph_tax ${sylph_tax_tsv_gz} \\
        --model_path ${model_path} \\
        --metadata_path ${metadata_path} \\
        --output ${meta.id}_reference_activity.tsv \\
        --sample_id ${meta.id} \\
        --group ${meta.group}

    ### Compress
    gzip ${meta.id}_reference_activity.tsv
    """
}
