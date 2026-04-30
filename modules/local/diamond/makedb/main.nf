process DIAMOND_MAKEDB {
    tag "${meta.id}"
    label "process_super_high"
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/57/575c0532e858df5beca6954b08df92227d9e2a9345d15a941711fd3b72ec3671/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-fef573c2fc53ab3c_1?_gl=1*9hrp84*_gcl_au*MTYxODc3ODU3Ni4xNzc3NDA2MTUz

    input:
    tuple val(meta) , path(fna_gz)

    output:
    tuple val(meta) , path("${meta.id}.dmnd")   , emit: dmnd
    path(".command.log")                        , emit: log
    path(".command.sh")                         , emit: script

    script:
    """
    ### Split FNA
    seqkit \\
        split2 \\
            ${fna_gz} \\
            --threads ${task.cpus} \\
            --by-size 50000 \\
            --out-dir split_fastas \\
            --extension '.gz' \\
            -o ${meta.id}

    ### Convert FNAs to FAAs
    for fasta in split_fastas/*.gz; do
        pyrodigal-gv \\
            -i \$fasta \\
            -a \${fasta}.pyrodigalgv.faa \\
            --jobs ${task.cpus} \\
            > /dev/null 2>&1
    done

    ### Combine FAAs into single file
    cat split_fastas/*.faa > ${meta.id}.pyrodigalgv.faa

    ### Create DIAMOND database
    diamond \\
        makedb \\
        --threads ${task.cpus} \\
        --in ${meta.id}.pyrodigalgv.faa \\
        -d ${meta.id}

    ### Cleanup
    rm -rf ${meta.id}.pyrodigalgv.faa split_fastas
    """
}
