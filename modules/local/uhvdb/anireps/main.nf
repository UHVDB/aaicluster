process UHVDB_ANIREPS {
    tag "${meta.id}"
    label 'process_low'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2e/2ef3ddfbf985e3fbe66d26b28c420d94a9e6055c07b54834129389fa6adf5321/data"
    publishDir "${publish_dir}", mode: 'copy', overwrite: true

    input:
    tuple val(meta) , path(new_fna_gz, stageAs: "new.fna.gz")
    path(uhvdb_fna_gz)
    tuple val(meta3), path(classify_tsv_gz)
    tuple val(meta4), path(completeness_tsv_gz)
    tuple val(meta5), path(mcl_gz)
    path(uhvdb_classify_tsv_gz)
    path(uhvdb_completeness_tsv_gz)
    path(old_reps_fna_gz)
    val(publish_dir)
    val(cluster_level)

    output:
    tuple val(meta), path("${meta.id}_info.tsv.gz")     , emit: tsv_gz
    tuple val(meta), path("new_${meta.id}_reps.fna.gz") , emit: new_fna_gz
    tuple val(meta), path("old_${meta.id}_reps.fna.gz") , emit: old_fna_gz  , optional: true
    // path ".command.log"                                     , emit: log
    // path ".command.sh"                                      , emit: script

    script:
    def use_uhvdb = uhvdb_fna_gz.size() > 0 ? "true" : "false"
    def uhvdb_classify = uhvdb_classify_tsv_gz.size() > 0 ? "--uhvdb_classify ${uhvdb_classify_tsv_gz} --uhvdb_completeness ${uhvdb_completeness_tsv_gz} --uhvdb_ids ${meta.id}.uhvdb_ids.txt" : ""
    """
    ### Extract all IDs
    zgrep "^>" ${new_fna_gz} | sed 's/>//g; s/\s.*//' > ${meta.id}.all_ids.txt
    if [ ${use_uhvdb} == "true" ]; then
        zgrep "^>" ${uhvdb_fna_gz} | sed 's/>//g; s/\s.*//' >> ${meta.id}.all_ids.txt
        zgrep "^>" ${uhvdb_fna_gz} | sed 's/>//g; s/\s.*//' > ${meta.id}.uhvdb_ids.txt
    fi

    ### Identify ANI reps
    uhvdb_ani_reps.py \\
        --mcl ${mcl_gz} \\
        --unique ${meta.id}.all_ids.txt \\
        --tsv ${classify_tsv_gz} \\
        --completeness ${completeness_tsv_gz} \\
        ${uhvdb_classify} \\
        --cluster_level ${cluster_level} \\
        --output_reps ${meta.id}_reps.tsv \\
        --output_new_reps new_${meta.id}_reps.tsv \\
        --cluster_info ${meta.id}_info.tsv

    ### Extract rep sequences
    if [ ${use_uhvdb} == "true" ]; then
        seqkit grep \\
            ${uhvdb_fna_gz} \\
            --pattern-file ${meta.id}_reps.tsv \\
            --threads ${task.cpus} \\
            --out-file old_${meta.id}_reps.fna.gz
        fasta_arg="${uhvdb_fna_gz} ${new_fna_gz}"
    else
        fasta_arg="${new_fna_gz}"
    fi

    seqkit grep \\
        \$fasta_arg \\
        --pattern-file new_${meta.id}_reps.tsv \\
        --threads ${task.cpus} \\
        --out-file new_${meta.id}_reps.fna.gz
        
    ### Compress
    gzip ${meta.id}_info.tsv

    ### Cleanup
    rm ${meta.id}_reps.tsv
    """
}
