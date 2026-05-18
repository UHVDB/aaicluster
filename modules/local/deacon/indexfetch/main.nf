process DEACON_INDEXFETCH {
    tag "deacon v0.13.2"
    label 'process_single'
    storeDir "${params.db_dir}/deacon/0.13.2"

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/952b6e5842219094ec38416e13448dd3dfbe59544821d3869499ef9d6efda4ad/data' :
        'community.wave.seqera.io/library/deacon:0.13.2--ce8c73e1e83e41ba' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-e608de423d227204_1

    output:
    path("panhuman-1.k31w15.idx")   , emit: index
    path(".command.log")            , emit: log
    path(".command.sh")             , emit: script

    script:
    """
    deacon index \\
        fetch \\
        panhuman-1
    """
}
