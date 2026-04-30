process UHVDB_AAICLUSTER {
    tag "${meta.id}"
    label 'process_medium'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/951a421e393d27a43650e0d55d6a1ae37ad4ce9f2124b14e29fce46853b6ac5c/data"
    // publishDir "${publish_dir}", mode: 'copy', overwrite: true
    
    input:
    tuple val(meta) , path(new_fna_gz)
    tuple val(meta2), path(old_fna_gz)
    tuple val(meta3), path(family_mcl)
    tuple val(meta4), path(subfamily_mcl)
    tuple val(meta5), path(genus_mcl)
    tuple val(meta6), path(subgenus_mcl)
    val(publish_dir)

    output:
    tuple val(meta) , path("${meta.id}.tsv.gz") , emit: tsv_gz
    path(".command.log")                        , emit: log
    path(".command.sh")                         , emit: script


    script:
    def family_arg = family_mcl ? "--family ${family_mcl}" : ""
    def subfamily_arg = subfamily_mcl ? "--subfamily ${subfamily_mcl}" : "--subfamily ''"
    def genus_arg = genus_mcl ? "--genus ${genus_mcl}" : "--genus ''"
    def subgenus_arg = subgenus_mcl ? "--subgenus ${subgenus_mcl}" : "--subgenus ''"
    
    """
    ### Combine new and old species reps ids
    zcat ${new_fna_gz} ${old_fna_gz} | zgrep "^>" | sed 's/>//g; s/\s.*//' >> ${meta.id}.all_ids.txt

    ### Generate cluster assignments at each rank
    uhvdb_aaicluster.py \\
        --species-reps ${meta.id}.all_ids.txt \\
        ${family_arg} \\
        ${subfamily_arg} \\
        ${genus_arg} \\
        ${subgenus_arg} \\
        -o ${meta.id}.tsv
    
    ### Compress
    gzip ${meta.id}.tsv
    """
}
