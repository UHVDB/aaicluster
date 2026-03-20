process BACPHLIP {
    tag "${meta.id}"
    label 'process_high'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bacphlip:0.9.6--91282ce9bce2984c' :
        'community.wave.seqera.io/library/bacphlip:0.9.6--0f0cde2d4f3aa51b'}"

    input:
    tuple val(meta), path(fna_gz)

    output:
    tuple val(meta) , path("${meta.id}.bacphlip.tsv.gz")    , emit: tsv_gz
    path ".command.log"                                     , emit: log
    path ".command.sh"                                      , emit: script

    script:
    """
    ### Decompress
    gunzip -c ${fna_gz} > ${meta.id}.fna

    ### Run BACPHLIP
    bacphlip \\
        --input_file ${meta.id}.fna \\
        --force_overwrite \\
        --multi_fasta

    ### Compress
    mv ${meta.id}.fna.bacphlip ${meta.id}.bacphlip.tsv
    gzip ${meta.id}.bacphlip.tsv

    ### Cleanup
    rm -rf ${meta.id} ${meta.id}.BACPHLIP_DIR/ ${meta.id}.hmmsearch.tsv ${meta.id}.fna
    """
}
