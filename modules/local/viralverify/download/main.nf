process VIRALVERIFY_DOWNLOAD {
    label 'process_single'
    storeDir "${params.db_dir}/viralverify/1.1"
    tag "viralVerify v1.1; db v1.1"

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b9/b902760a469d7c202c608a84699f6f60f5683e263e05fc72342e3839bc32cc9b/data' :
        'community.wave.seqera.io/library/wget_gzip:01478ac204474caa' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-d36a20bb5007fd79_1

    output:
    path "nbc_hmms.hmm" , emit: nbc_hmms

    script:
    """
    ### Download database
    wget -O nbc_hmms.hmm.gz  https://ndownloader.figshare.com/files/17904323

    ### Decompress
    gunzip nbc_hmms.hmm.gz
    """
}
