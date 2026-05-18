process SYLPH_TAXDOWNLOAD {
    tag "sylph-tax v1.8.0"
    label 'process_single'
    storeDir "${params.db_dir}/sylphtax"

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d2/d29bc4c5102792d7844a899894b64f8d1b6121534e5598598a42afe8f4af8755/data' :
        'community.wave.seqera.io/library/sylph-tax_polars_gzip:56cf177a4e55d901' }"
    // Singularity: https://wave.seqera.io/view/builds/bd-dff34d92b571a9f0_1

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
