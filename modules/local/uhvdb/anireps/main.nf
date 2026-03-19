process UHVDB_ANIREPS {
    tag "${meta.id}"
    label 'process_low'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2e/2ef3ddfbf985e3fbe66d26b28c420d94a9e6055c07b54834129389fa6adf5321/data"
    storeDir "${publish_dir}/"

    input:
    tuple val(meta), path(new_fna_gz, stageAs: "new.fna.gz"), path(uhvdb_fna_gz), path(tsv_gz), path(completeness_tsv_gz), path(mcl_gz), path(uhvdb_metadata_tsv_gz)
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
    def uhvdb_metadata = uhvdb_metadata_tsv_gz.size() > 0 ? "--uhvdb_metadata ${uhvdb_metadata_tsv_gz}" : ""
    """
    ### Extract all IDs
    zgrep "^>" ${new_fna_gz} | sed 's/>//g; s/\s.*//' > ${meta.id}.all_ids.txt
    if [ ${use_uhvdb} == "true" ]; then
        zgrep "^>" ${uhvdb_fna_gz} | sed 's/>//g; s/\s.*//' >> ${meta.id}.all_ids.txt
    fi

    ### Identify ANI reps
    uhvdb_ani_reps.py \\
        --mcl ${mcl_gz} \\
        --unique ${meta.id}.all_ids.txt \\
        --tsv ${tsv_gz} \\
        --completeness ${completeness_tsv_gz} \\
        ${uhvdb_metadata} \\
        --cluster_level ${cluster_level} \\
        --output_reps ${meta.id}_reps.tsv \\
        --output_new_reps new_${meta.id}_reps.tsv \\
        --cluster_info ${meta.id}_info.tsv

    ### Extract rep sequences
    if [ ${use_uhvdb} == "true" ]; then
        fasta_arg="${uhvdb_fna_gz}"
        seqkit grep \\
            ${uhvdb_fna_gz} \\
            --pattern-file ${meta.id}_reps.tsv \\
            --threads ${task.cpus} \\
            --out-file old_${meta.id}_reps.fna.gz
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
