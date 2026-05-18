process UHBDB_DOWNLOAD {
    label 'process_single'
    storeDir "${params.db_dir}/uhbdb/1.0"
    tag "CheckV v1.0.3; db v1.5"

    output:
    path "checkv_db/*"  , emit: checkv_db

    script:
    """
    ### Download database
    wget https://s3.kopah.uw.edu/uhbdb/2026-03-05.tar -O uhbdb_2026-03-05.tar
    wget https://s3.kopah.uw.edu/uhbdb/2026-03-11.tar -O uhbdb_2026-03-11.tar
    wget https://s3.kopah.uw.edu/uhbdb/2026-03-18.tar -O uhbdb_2026-03-18.tar

    ### Extract database
    mkdir -p uhbdb
    tar -xvf uhbdb_2026-03-05.tar -C uhbdb
    tar -xvf uhbdb_2026-03-11.tar -C uhbdb

    ### Cleanup
    rm uhbdb_2026-03-05.tar
    rm uhbdb_2026-03-11.tar
    """
}
