process PROPAGATE {
    tag "${meta.id}"
    label 'process_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/71/71b03d9b23b14120f18645cb8fa381cf9aef31d9c4d729e17b3794113ee43c3c/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-e0b94770d87c3994_1?_gl=1*1q25evy*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjI4MzYwNDAyMC4xNzc0NDYzOTA1LjE3NzQ0NjM5MDU.
    // publishDir "${params.output_dir}/${params.new_release_id}_outputs/assemblyanalyze/propagate/${meta.id}", mode: 'copy', overwrite: true

    input:
    tuple val(meta) , path(spring), path(assembly_fna_gz)
    tuple val(meta2), path(classify_tsv_gz)

    output:
    tuple val(meta), path("${meta.id}.propagate.tsv.gz")    , emit: tsv_gz
    path(".command.log") , emit: log
    path(".command.sh") , emit: script

    script:
    def spring_out      = meta.single_end ? "${meta.id}.fastq.gz" : "${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz"
    def propagate_reads = meta.single_end ? "-u ${meta.id}.fastq.gz" : "-r ${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz"
    """
    ### Decompress
    gzip -c -d ${assembly_fna_gz} > ${meta.id}.fasta

    ### convert genomad to coords
    echo -e "scaffold\\tfragment\\tstart\\tstop" > ${meta.id}.coords.tsv

    zcat ${classify_tsv_gz} | grep '^.*|provirus' | grep -E 'confident|uncertain' | \\
    sed -E 's/^>//; s/(^[^|]+)\\|provirus_([0-9]+)_([0-9]+).*/\\1\\t\\1|provirus_\\2_\\3\\t\\2\\t\\3/' \\
    >> ${meta.id}.coords.tsv || true

    cut -f1 ${meta.id}.coords.tsv > ${meta.id}.ids.txt

    ### remove description (after space) from sequence headers
    sed '/^>/ s/ .*//' ${meta.id}.fasta | \\
    seqkit grep \\
        -f ${meta.id}.ids.txt \\
        -o ${meta.id}.renamed.fasta

    ### Extract reads from spring archive
    spring \\
        --decompress \\
        --input-file ${spring} \\
        --output-file ${spring_out} \\
        --gzipped-fastq \\
        --num-threads ${task.cpus}

    ### Run Propagate if any proviruses were detected
    if [ "\$(grep -c '^' ${meta.id}.coords.tsv)" -eq 1 ] || [ "\$(grep -c '^>' ${meta.id}.renamed.fasta)" -eq 0 ]; then
        echo "No proviruses detected. Propagate will not be run."
        touch ./${meta.id}.propagate.tsv
    else
        Propagate \\
        -f ${meta.id}.renamed.fasta \\
        -v ${meta.id}.coords.tsv \\
        ${propagate_reads} \\
        -o ${meta.id}.propagate \\
        -t ${task.cpus}

        touch ${meta.id}.propagate.tsv

        mv ${meta.id}.propagate/${meta.id}.propagate.tsv ./${meta.id}.propagate.tsv
    fi

    ### Cleanup
    rm -rf ${meta.id}.propagate ${meta.id}.fasta ${meta.id}.renamed.fasta ${meta.id}.coords.tsv \\
    *.fastq.gz ${meta.id}.ids.txt

    ### Compress
    gzip ${meta.id}.propagate.tsv
    """
}
