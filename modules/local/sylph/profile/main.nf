process SYLPH_PROFILE {
    tag "${meta.id}"
    label 'process_high'

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/1e/1e8bccbf6e4f4eec6a5bbd410ee3daf615bbc1d0dbc65db4ef79f4a38c593a7a/data' :
        'community.wave.seqera.io/library/spring_sylph:bf7d8911191b10cd' }"

    input:
    tuple val(meta) , path(spring)
    path(virus_db)
    path(bac_db)

    output:
    tuple val(meta), path("${meta.id}.profile.tsv.gz")  , emit: tsv_gz
    path ".command.log"                                 , emit: log
    path ".command.sh"                                  , emit: script

    script:
    def spring_out  = meta.single_end ? "${meta.id}.fastq.gz" : "${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz"
    def sylph_reads = meta.single_end ? "-r ${meta.id}.fastq.gz" : "-1 ${meta.id}_R1.fastq.gz -2 ${meta.id}_R2.fastq.gz"
    """
    ### decompress spring
    spring \\
        --decompress \\
        --input-file ${spring} \\
        --output-file ${spring_out} \\
        --gzipped-fastq \\
        --num-threads ${task.cpus}

    ### run sylph profile
    sylph profile \\
        ${virus_db} \\
        ${bac_db} \\
        ${sylph_reads} \\
        --output-file ${meta.id}.profile.tsv \\
        -t ${task.cpus} \\
        --min-number-kmers 3 \\
        --estimate-unknown

    ### Compress
    gzip ${meta.id}.profile.tsv

    ### Cleanup
    rm -rf *.fastq.gz
    """
}
