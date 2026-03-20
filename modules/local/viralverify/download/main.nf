process VIRALVERIFY_DOWNLOAD {
    label 'process_single'
    storeDir "${params.db_dir}/viralverify/1.1"
    tag "viralVerify v1.1; db v1.1"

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
