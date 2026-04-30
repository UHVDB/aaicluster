process UHVDB_REPGRAPH {
    tag "${meta.id}"
    label 'process_low'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/951a421e393d27a43650e0d55d6a1ae37ad4ce9f2124b14e29fce46853b6ac5c/data"

    input:
    tuple val(meta) , path(gani_gz)
    tuple val(meta2), path(new_fna_gz) , path(old_fna_gz)

    output:
    path("${meta.id}.gani_reps2graph.tsv.gz")   , emit: gani_gz
    // path ".command.log"                                         , emit: log
    // path ".command.sh"                                          , emit: script

    script:
    """
    ### Extract IDs of all sequences
    zgrep "^>" ${new_fna_gz} | sed 's/^>//' > ${meta.id}.ids.txt
    zgrep "^>" ${old_fna_gz} | sed 's/^>//' >> ${meta.id}.ids.txt

    ### Extract subgraph of GANI graph that includes only the sequences in the current cluster
    uhvdb_repsgraph.py \\
        --input_ids ${meta.id}.ids.txt \\
        --input_graph ${gani_gz} \\
        --output_graph ${meta.id}.gani_reps2graph.tsv
    
    ### Compress output graph
    gzip ${meta.id}.gani_reps2graph.tsv

    ### Cleanup
    rm ${meta.id}.ids.txt
    """
}
