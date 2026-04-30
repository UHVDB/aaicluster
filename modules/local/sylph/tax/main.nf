process SYLPH_TAX {
    tag "${meta.id}"
    label 'process_single'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/54/54d4f3caf3be45c64885614f53ea41c2a10742e9e8c58fa8c17e8fe0bc6e59db/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-302745c02f206202_1?_gl=1*1ol10gw*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjEzMjQ2MzMyOTAuMTc3NTUxMDAzNS4xNzc1NTEwMDM0
    // storeDir "${params.output_dir}/${params.new_release_id}_outputs/referenceanalyze/sylphtax/${meta.id}"

    input:
    tuple val(meta) , path(tsv_gz)
    path(sylphtax_db)
    path(uhdvb_meta)
    val(bac_meta)

    output:
    tuple val(meta), path("${meta.id}.sylph-tax.tsv.gz")    , emit: tsv_gz
    path ".command.log"                                     , emit: log
    path ".command.sh"                                      , emit: script

    script:
    """
    ### run sylph-tax
    gunzip -c ${tsv_gz} > ${meta.id}.profile.tsv

    sylph-tax taxprof \\
        ${meta.id}.profile.tsv \\
        -t ${uhdvb_meta} ${sylphtax_db}/${bac_meta} \\
        -a \\
        -o ${meta.id}.sylph-tax

    ### Compress
    gzip -c ${meta.id}.sylph-tax* > ${meta.id}.sylph-tax.tsv.gz

    ### Cleanup
    rm -rf ${meta.id}.profile.tsv
    """
}
