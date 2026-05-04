process UHVDB_DOWNLOAD {
    tag "UHVDB v5.1.0"
    label 'process_single'
    storeDir "${params.uhvdb_dir}"

    output:
    path("uhvdb_v5.0.0_final_metadata.tsv.gz")                  , emit: metadata_tsv_gz
    path("uhvdb_v5.0.0_unique_reps.fna.gz")                     , emit: unique_reps_fna_gz
    path("uhvdb_v5.0.0_protein_annotations.tsv.gz")             , emit: protein_annotations_tsv_gz
    path("uhvdb_v5.0.0_proteinsimilarity.tsv.gz")               , emit: proteinsimilarity_tsv_gz
    path("uhvdb_v5.0.0_genomovars_gani.tsv.gz")                 , emit: genomovars_gani_tsv_gz
    path("uhvdb_v5.0.0_species_gani.tsv.gz")                    , emit: species_gani_tsv_gz
    path("uhvdb_v5.0.0_proteins.faa.gz")                        , emit: proteins_faa_gz
    path("crispr_spacers.progenomes3_spire.gtdb_r220.tsv.gz")   , emit: crispr_spacers_tsv_gz
    path("crispr_spacers.spire_progenomes3.fna.gz")             , emit: crispr_spacers_fna_gz

    script:
    """
    ### Download UHVDB files
    wget https://zenodo.org/api/records/19956287/files-archive -O uhvdb_v5.0.0.zip

    ### Extract UHVDB files
    unzip uhvdb_v5.0.0.zip

    ### Cleanup
    rm uhvdb_v5.0.0.zip
    """
}
