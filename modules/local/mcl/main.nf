process MCL {
    tag "${meta.id}"
    label 'process_super_high'
    container "https://depot.galaxyproject.org/singularity/mcl%3A22.282--pl5321h7b50bb2_4"

    input:
    tuple val(meta), path(tsv_gz)

    output:
    tuple val(meta), path("${meta.id}_mcl.gz")      , emit: mcl_gz
    // path(".command.log")                            , emit: log
    // path(".command.sh")                             , emit: script

    script:
    """
    ### Decompress
    gunzip -c ${tsv_gz} > ${meta.id}_gani.tsv

    ### Run MCL
    mcl \\
        ${meta.id}_gani.tsv \\
        --abc \\
        -sort revsize \\
        -te ${task.cpus} \\
        -o ${meta.id}_mcl

    ### Compress
    gzip ${meta.id}_mcl

    ### Cleanup
    rm ${meta.id}_gani.tsv
    """
}
