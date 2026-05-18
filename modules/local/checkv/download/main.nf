process CHECKV_DOWNLOAD {
    label 'process_single'
    storeDir "${params.db_dir}/checkv/uhvdb"
    tag "CheckV v1.0.3; db UHVDB v5.1.0"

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
