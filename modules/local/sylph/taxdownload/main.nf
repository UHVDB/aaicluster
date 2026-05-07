process SYLPH_TAXDOWNLOAD {
    tag "sylph-tax v1.8.0"
    label 'process_single'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fe/fed7d6d9a3cc2dcfe6eaef0e4c1565956798830151e440412dee68dbb94d538e/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-d8097a63f030e483_1?_gl=1*1s4la28*_gcl_au*MTYxODc3ODU3Ni4xNzc3NDA2MTUz
    storeDir "${params.db_dir}/sylphtax"

    input:
    path(uhvdb_metadata_tsv_gz)

    output:
    path "sylphtax_db"                      , emit: db
    path "uhvdb_metadata_sylphtax.tsv.gz"   , emit: tsv_gz
    path ".command.log"                     , emit: log
    path ".command.sh"                      , emit: script

    script:
    """
    ### Download sylph-tax
    sylph-tax download --download-to sylphtax_db

    ### Create sylph-tax database
    uhvdb_to_sylphtax.py \\
        --metadata ${uhvdb_metadata_tsv_gz} \\
        --output uhvdb_metadata_sylphtax.tsv

    ### Compress sylph-tax database
    gzip -c uhvdb_metadata_sylphtax.tsv > uhvdb_metadata_sylphtax.tsv.gz
    """
}
