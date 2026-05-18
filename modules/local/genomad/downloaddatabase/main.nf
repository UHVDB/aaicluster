process GENOMAD_DOWNLOADDATABASE {
    label 'process_single'
    storeDir "${params.db_dir}/genomad/1.9"
    tag "geNomad v1.9; db v1.11"

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4f/4fe9911ad6a5f03a5497e98bb023d1c74d8caedfafa949cc45a5532f0a241460/data' :
        'community.wave.seqera.io/library/genomad:1.9.0--b79b06418325a200' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-c61866093d052cb9_1

    output:
    path "genomad_db/"      , emit: genomad_db

    script:
    """
    ### Download genomad's database
    genomad \\
        download-database .
    """
}
