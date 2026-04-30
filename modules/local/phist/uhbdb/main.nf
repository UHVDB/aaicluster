process PHIST_UHBDB {
    tag "${meta.id}"
    label "process_super_high"
    maxForks 50
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/cab6449d122c21a185b00ab64056d8f14c2c685777f30ba1bb88bbc4345239d9/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-36c88a37ee2b3531_1?_gl=1*sw986b*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMx


    input:
    tuple val(meta) , val(agcs)
    tuple val(meta2), path(virus_db)

    output:
    tuple val(meta), path("${meta.id}.phist.min.csv.gz"), emit: csv_gz
    path(".command.log")                                , emit: log
    path(".command.sh")                                 , emit: script

    script:
    def agc_lst = agcs.collect { agc -> agc.toString() }.join(' ')
    """
    ### Create an input file for aria2c
    mkdir -p host_fastas

    for agc in ${agc_lst}; do
        agc getcol \\
            \${agc} \\
            -g 1 \\
            -o host_fastas/ \\
            -t ${task.cpus}
    done


    ### Run phist on virus fasta and host fasta chunk
    phist.py \\
        ${virus_db} \\
        host_fastas/ \\
        ${meta.id}.phist.csv \\
        ${meta.id}.phist_preds.csv \\
        -t ${task.cpus}

    kmer-db distance \\
        min \\
        -min 0.2 \\
        ${meta.id}.phist.csv \\
        ${meta.id}.phist.min.csv

    ### Compress
    gzip ${meta.id}.phist.csv ${meta.id}.phist.min.csv

    ### Cleanup
    rm -rf ${meta.id}.phist_preds.csv host_fastas/ ${meta.id}.phist.csv
    """
}