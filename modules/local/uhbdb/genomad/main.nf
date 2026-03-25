process UHBDB_GENOMAD {
    tag "${meta.id}"
    label 'process_super_high'
    maxForks 50
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a4/a40bce9ad4206a679f8299e19b9a8846b5cab3bf6dedaa9c9ef8fb35429c0e72/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-e7d61f15109ad6ea_1?_gl=1*w9prr3*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjE4NTk4OTgwNjYuMTc3NDAzOTk3NC4xNzc0MDM5OTc0

    input:
    tuple val(meta), val(uhbdb_dir)
    path(genomad_db)

    output:
    tuple val(meta), path("${meta.id}_virus.fna.gz")            , emit: fna_gz
    tuple val(meta), path("${meta.id}_virus_summary.tsv.gz")    , emit: summary_tsv_gz
    tuple val(meta), path("${meta.id}_virus_genes.tsv.gz")      , emit: genes_tsv_gz
    // path(".command.log")                                        , emit: log
    // path(".command.sh")                                         , emit: script

    script:
    def filter1         = '( ( \$virus_score >= 0.7 && \$length >= 2000 ) || ( \$taxonomy =~ "Inoviridae" ) )'
    def filter2         = '!( \$taxonomy =~ "Caudoviricetes" && \$length < 10000 )'
    def filter3         = '!( \$taxonomy =~ "Inoviridae" && ( \$length < 4500 || \$length > 12500 ) )'
    def filter4         = '!( \$taxonomy == "Unclassified" )'
    def filter5         = '( ( \$taxonomy =~ "viricetes" ) || ( \$taxonomy =~ "Anelloviridae" ) )'
    """
    ### Extract UHBDB archive
    mkdir -p uhbdb_fastas

    agc getcol \\
        ${uhbdb_dir} \\
        -g 1 \\
        -o host_fastas/ \\
        -t ${task.cpus}

    seqkit \\
        seq \\
        --threads ${task.cpus} \\
        --min-len 2000 \\
        host_fastas/* \\
        --out-file combined_filtered.fasta.gz

    ### Run geNomad
    genomad \\
        end-to-end \\
        combined_filtered.fasta.gz \\
        genomad_results \\
        ${genomad_db} \\
        --threads ${task.cpus} \\
        --splits 5 --relaxed

    ### Save virus outputs
    gzip -c genomad_results/*_summary/*_virus_summary.tsv > ${meta.id}_virus_summary.tsv.gz
    gzip -c genomad_results/*_summary/*_virus_genes.tsv > ${meta.id}_virus_genes.tsv.gz

    ### Remove LQ
    csvtk filter2 \\
        ${meta.id}_virus_summary.tsv.gz \\
        --tabs \\
        --filter '${filter1} && ${filter2} && ${filter3} && ${filter4} && ${filter5}' \\
        --num-cpus ${task.cpus} \\
    | csvtk cut --tabs \\
        --fields "seq_name" \\
        --out-file ${meta.id}_filtered_genomad.txt

    seqkit grep \\
        genomad_results/*_summary/*_virus.fna \\
        --threads ${task.cpus} \\
        --pattern-file ${meta.id}_filtered_genomad.txt \\
        --out-file ${meta.id}_virus.fna.gz

    ### Cleanup
    rm -rf genomad_results/ combined_filtered.fasta.gz ${meta.id}_filtered_genomad.txt
    """
}
