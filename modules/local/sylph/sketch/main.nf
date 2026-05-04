process SYLPH_SKETCH {
    tag "sylph_db"
    label 'process_super_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3e/3e678678322b2a46d8e09296a4b45c99e484be4c65a81090e971b2a1b1ad1ba5/data' :
        'https://wave.seqera.io/view/inspect?image=community.wave.seqera.io/library/sylph:0.9.0--85a7c1bbf701388f&platform=linux/amd64' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-a3b9cbc5cd2b6005_1?_gl=1*1t6c325*_gcl_au*MTYxODc3ODU3Ni4xNzc3NDA2MTUz

    storeDir "${params.output_dir}/uhvdb_${params.new_release_id}/"

    input:
    tuple val(meta), path(fna)

    output:
    tuple val(meta), path("${meta.id}.c200.syldb")   , emit: syldb

    script:
    """
    ### Create sylph sketch from reference fasta
    sylph sketch \\
        --genomes ${fna} \\
        -t ${task.cpus} \\
        --individual-records \\
        --out-name-db ${meta.id}.c200 \\
        -c 200
    """
}
