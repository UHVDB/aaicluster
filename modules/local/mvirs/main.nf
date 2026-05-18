process MVIRS {
    tag "${meta.id}"
    label 'process_high'
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5c/5cd049093b56a8b20fc4d3f3020bfcc98654fcfebd6cfb51e39044053767c134/data"
    // Singularity: https://wave.seqera.io/view/builds/bd-26dd51ed2f0d134e_1?_gl=1*i972r1*_gcl_au*MjAzNjUwMjg1NC4xNzczMDkwMzMxLjE4NTk4OTgwNjYuMTc3NDAzOTk3NC4xNzc0MDM5OTc0

    input:
    tuple val(meta) , path(spring), path(assembly_fna_gz), path(classify_tsv_gz)

    output:
    tuple val(meta), path("${meta.id}.mvirs.fasta.gz")      , emit: mvirs_fasta_gz
    tuple val(meta), path("${meta.id}.virus_genomes.fna.gz"), emit: virus_fna_gz
    path ".command.log"                                     , emit: log
    path ".command.sh"                                      , emit: script

    script:
    def ignore          = task.attempt == 3 ? "|| true" : ""
    def spring_out      = meta.single_end ? "${meta.id}.fastq.gz" : "${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz"
    def mvirs_reads     = meta.single_end ? "-r ${meta.id}.fastq.gz" : "-f ${meta.id}_R1.fastq.gz -r ${meta.id}_R2.fastq.gz"
    """
    ### Extract virus genomes from assembly
    csvtk filter2 \\
        ${classify_tsv_gz} \\
        --tabs \\
        --filter '( \$uhvdb_virus_classification == "confident" ) || ( \$uhvdb_virus_classification == "uncertain" )' | \\
    csvtk mutate \\
        --tabs \\
        --fields seq_name \\
        --name contig_id \\
        -p "^(.+?)\\|" | \\
    csvtk cut \\
        --tabs \\
        --fields contig_id \\
        --out-file ${meta.id}.virus_genomes.txt

    seqkit grep \\
        ${assembly_fna_gz} \\
        --pattern-file ${meta.id}.virus_genomes.txt \\
        -o ${meta.id}.virus_genomes.fna.gz

    ### Extract reads from spring archive
    spring \\
        --decompress \\
        --input-file ${spring} \\
        --output-file ${spring_out} \\
        --gzipped-fastq \\
        --num-threads ${task.cpus}

    # skip if no viral genomes detected
    if [ \$(zgrep -c "^>" ${meta.id}.virus_genomes.fna.gz) == 0 ]; then
        echo "No viral genomes detected in mine report. Skipping mVIRs."
        touch ${meta.id}.mvirs.fasta
        touch ${meta.id}.mvirs.bam
    # skip if reverse read missing
    elif [ "${meta.single_end}" == "true" ]; then
        echo "Reads not paired end, skipping."
        touch ${meta.id}.mvirs.fasta
        touch ${meta.id}.mvirs.bam
    else
        mvirs index \\
            -f ${meta.id}.virus_genomes.fna.gz

        # if read names end with /1 + /2 OR .1 + .2, run modified mvirs oprs script
        first_id=\$(zcat ${meta.id}_R1.fastq.gz | head -n 1 | awk '{print \$1}')
        if [[ "\$first_id" =~ [/.][12]\$ ]]; then
            mvirs_fix.py oprs \\
                -db ${meta.id}.virus_genomes.fna.gz \\
                ${mvirs_reads} \\
                -t ${task.cpus} \\
                -o ${meta.id}.mvirs \\
                -m \\
                ${ignore}
        else
            mvirs oprs \\
                -db ${meta.id}.virus_genomes.fna.gz \\
                ${mvirs_reads} \\
                -t ${task.cpus} \\
                -o ${meta.id}.mvirs \\
                -m \\
                ${ignore}
        fi
        touch ${meta.id}.mvirs.fasta
    fi

    ### Cleanup
    rm -f ${meta.id}.virus_genomes.txt *.fastq.gz *.mvirs.bam *.mvirs.clipped *.mvirs.oprs ${meta.id}.virus_genomes.fna.gz.*

    ### Compress
    gzip ${meta.id}.mvirs.fasta
    """
}
