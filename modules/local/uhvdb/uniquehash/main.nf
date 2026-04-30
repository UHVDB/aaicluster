process UHVDB_UNIQUEHASH {
    tag "${meta.id}"
    label 'process_super_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/951a421e393d27a43650e0d55d6a1ae37ad4ce9f2124b14e29fce46853b6ac5c/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-a7bc37d3e43f08de_1?_gl=1*1rk09ym*_gcl_au*MTI1MzgxOTA5MC4xNzY4MjM1MzM1
    
    input:
    tuple val(meta), path(new_seqhasher_tsv_gzs)
    path(uhvdb_metadata_tsv_gz)
    val(publish_dir)

    output:
    tuple val(meta), path("hq_hc_viruses_seqhasher.tsv.gz") , emit: tsv_gz
    tuple val(meta), path("new_seqhasher.fna.gz")           , emit: fna_gz
    path ".command.log"                                     , emit: log
    path ".command.sh"                                      , emit: script

    script:
    def uhvdb_metadata_tsv_gz_input = uhvdb_metadata_tsv_gz ? "--uhvdb_metadata_tsv ${uhvdb_metadata_tsv_gz}" : "--uhvdb_metadata_tsv ''"
    """
    ### Concatenate TSVs
    touch ${meta.id}.combined_seqhasher.tsv
    gzip ${meta.id}.combined_seqhasher.tsv

    for file in ${new_seqhasher_tsv_gzs}; do
        cat \${file} >> ${meta.id}.combined_seqhasher.tsv.gz
    done

    zcat ${meta.id}.combined_seqhasher.tsv.gz | head -n 1

    ### Run unique hash
    uhvdb_unique_hash.py \\
        --input_seqhash_tsv ${meta.id}.combined_seqhasher.tsv.gz \\
        ${uhvdb_metadata_tsv_gz_input} \\
        --output_combined_seqhash_tsv hq_hc_viruses_seqhasher.tsv \\
        --output_new_unique_fna new_seqhasher.fna

    ### Compress
    gzip hq_hc_viruses_seqhasher.tsv new_seqhasher.fna

    ### Cleanup
    rm -rf ${meta.id}.combined_seqhasher.tsv.gz
    """
}
