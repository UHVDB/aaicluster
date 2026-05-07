process UHVDB_DOWNLOAD {
    tag "UHVDB v5.1.0"
    label 'process_single'
    storeDir "${params.uhvdb_dir}"

    output:
    path("uhvdb_metadata.tsv.gz")                               , emit: metadata_tsv_gz
    path("uhvdb_unique_reps.fna.gz")                            , emit: unique_reps_fna_gz
    path("uhvdb_protein_annotations.tsv.gz")                    , emit: protein_annotations_tsv_gz
    path("uhvdb_proteinsimilarity.tsv.gz")                      , emit: proteinsimilarity_tsv_gz
    path("uhvdb_genomovars_gani.tsv.gz")                        , emit: genomovars_gani_tsv_gz
    path("uhvdb_species_gani.tsv.gz")                           , emit: species_gani_tsv_gz
    path("uhvdb_proteins.faa.gz")                               , emit: proteins_faa_gz
    path("crispr_spacers.progenomes3_spire.gtdb_r220.tsv.gz")   , emit: crispr_spacers_tsv_gz, optional: true
    path("crispr_spacers.spire_progenomes3.fna.gz")             , emit: crispr_spacers_fna_gz, optional: true

    script:
    """
    ### Download UHVDB files
    wget https://zenodo.org/api/records/19956287/files-archive -O uhvdb_v5.0.0.zip

    ### Extract UHVDB files
    unzip uhvdb_v5.0.0.zip

    ### Rename files
    mv *_metadata.tsv.gz uhvdb_metadata.tsv.gz
    mv *_unique_reps.fna.gz uhvdb_unique_reps.fna.gz
    mv *_protein_annotations.tsv.gz uhvdb_protein_annotations.tsv.gz
    mv *_proteinsimilarity.tsv.gz uhvdb_proteinsimilarity.tsv.gz
    mv *_genomovars_gani.tsv.gz uhvdb_genomovars_gani.tsv.gz
    mv *_species_gani.tsv.gz uhvdb_species_gani.tsv.gz
    mv *_protein.faa.gz uhvdb_proteins.faa.gz

    ### Cleanup
    rm uhvdb_v5.0.0.zip
    """
}
