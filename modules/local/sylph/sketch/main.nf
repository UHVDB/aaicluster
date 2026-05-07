process SYLPH_SKETCH {
    tag "sylph_db"
    label 'process_super_high'
    storeDir "${params.uhvdb_dir}"

    conda (workflow.containerEngine in ['singularity', 'apptainer', 'docker'] ? null : "${moduleDir}/environment.yml")
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/25/254e877a7a978b77e6f90e80fb5d90f652b03299357d5dab4501135f81a3995b/data' :
        'community.wave.seqera.io/library/seqkit_sylph-tax_sylph_csvtk:c957b741203d19a5' }"

    input:
    path(tsv_gz)
    path(fna_gz)

    output:
    path("uhvdb_species_reps.c200.syldb")   , emit: syldb
    path("uhvdb_species_reps.fna.gz")       , emit: fna_gz

    script:
    """
    ### Extract species reps from UHVDB
    csvtk \\
        cut \\
        ${tsv_gz} \\
        --tabs \\
        --fields species_rep | \\
    csvtk \\
        uniq \\
        --tabs \\
        --no-header-row \\
        --out-file uhvdb_species_reps.txt

    seqkit grep \\
        ${fna_gz} \\
        --pattern-file uhvdb_species_reps.txt \\
        --out-file uhvdb_species_reps.fna.gz

    ### Create sylph sketch from reference fasta
    sylph sketch \\
        --genomes uhvdb_species_reps.fna.gz \\
        -t ${task.cpus} \\
        --individual-records \\
        --out-name-db uhvdb_species_reps.c200 \\
        -c 200
    """
}
