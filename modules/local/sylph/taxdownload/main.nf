process SYLPH_TAXDOWNLOAD {
    tag "sylph-tax v1.8.0"
    label 'process_single'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/54/54d4f3caf3be45c64885614f53ea41c2a10742e9e8c58fa8c17e8fe0bc6e59db/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-302745c02f206202_1?_gl=1*1ol10gw*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjEzMjQ2MzMyOTAuMTc3NTUxMDAzNS4xNzc1NTEwMDM0
    storeDir "${params.db_dir}/sylphtax"

    output:
    path("sylphtax_db")    , emit: db
    path ".command.log"                     , emit: log
    path ".command.sh"                      , emit: script

    script:
    """
    ### Download sylph-tax
    sylph-tax download --download-to sylphtax_db
    """
}
