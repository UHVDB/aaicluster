process DIAMOND_BLASTP2 {
    tag "${meta.id}"
    label 'process_super_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b0/b02ee5b879ab20cb43dc8a37f94cd193ff903431c91aa9fa512d697ad2ce60d0/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-218fef62763f7568_1?_gl=1*1rtwf0g*_gcl_au*NTUzODYxMTI2LjE3Njc2NTE5OTY.

    input:
    tuple val(meta) , path(faa_gz), path(dmnd)

    output:
    tuple val(meta), path("${meta.id}.diamond_blastp.tsv.gz")   , emit: tsv_gz
    path(".command.log")                                        , emit: log
    path(".command.sh")                                         , emit: script

    script:
    """
    ### Run DIAMOND
    diamond \\
        blastp \\
        -k 0 -e 1e-3 --very-sensitive \\
        --query ${faa_gz} \\
        --db ${dmnd} \\
        --threads ${task.cpus} \\
        --outfmt 6 \\
        --out ${meta.id}.diamond_blastp.tsv

    ### Compress
    gzip ${meta.id}.diamond_blastp.tsv
    gzip ${meta.id}.pyrodigalgv.faa
    """
}
