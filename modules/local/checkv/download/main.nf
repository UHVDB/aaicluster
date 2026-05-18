process CHECKV_DOWNLOAD {
    label 'process_single'
    storeDir "${params.db_dir}/checkv/uhvdb"
    tag "CheckV v1.0.3; db UHVDB v5.1.0"
    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b9/b902760a469d7c202c608a84699f6f60f5683e263e05fc72342e3839bc32cc9b/data' :
        'community.wave.seqera.io/library/wget_gzip:01478ac204474caa' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-d36a20bb5007fd79_1

    output:
    path "checkv_db/"  , emit: checkv_db

    script:
    """
    ### Download database
    wget https://s3.kopah.uw.edu/uhvdb-checkv/v5/checkv_db.tar.gz -O checkv_db.tar.gz

    ### Extract database
    mkdir -p checkv_db
    tar -xvf checkv_db.tar.gz -C checkv_db --strip-components=12

    ### Cleanup
    rm checkv_db.tar.gz
    """
}
