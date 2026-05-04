process SYLPH_SKETCH {
    tag "sylph_db"
    label 'process_super_high'
    storeDir "${params.output_dir}/uhvdb_${params.new_release_id}/"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        '' :
        'community.wave.seqera.io/library/seqkit_sylph-tax_sylph_csvtk:c957b741203d19a5' }"

    input:
    path(tsv_gz)
    path(fna_gz)

    output:
    path("uhvdb_species_reps.c200.syldb")   , emit: syldb

    script:
    """
    ### Extract species reps from UHVDB


    ### Create sylph sketch from reference fasta
    sylph sketch \\
        --genomes ${fna_gz} \\
        -t ${task.cpus} \\
        --individual-records \\
        --out-name-db ${meta.id}.c200 \\
        -c 200
    """
}
