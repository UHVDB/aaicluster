process UHBDB_SPLIT {
    tag "${meta.id}"
    label 'process_super_high'
    maxForks 50
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a4/a40bce9ad4206a679f8299e19b9a8846b5cab3bf6dedaa9c9ef8fb35429c0e72/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-e7d61f15109ad6ea_1?_gl=1*w9prr3*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjE4NTk4OTgwNjYuMTc3NDAzOTk3NC4xNzc0MDM5OTc0

    input:
    tuple val(meta), path(uhbdb_dir)

    output:
    tuple val(meta), path("split_fastas/*")     , emit: fastas_gz, optional: true

    script:
    """
    ### Extract UHBDB archive
    mkdir -p host_fastas

    agc getcol \\
        ${uhbdb_dir}/*.agc \\
        -g 1 \\
        -o host_fastas/ \\
        -t ${task.cpus}

    seqkit \\
        seq \\
        host_fastas/* \\
        --threads ${task.cpus} \\
        --min-len 2000 \\
        --out-file ${meta.id}.fasta.gz

    seqkit \\
        split2 \\
            ${meta.id}.fasta.gz \\
            --threads ${task.cpus} \\
            --by-size 25000 \\
            --out-dir split_fastas

    rm -rf host_fastas/ ${meta.id}.fasta.gz
    """
}
