# Outputs
*More detailed file descriptions coming soon!*

## Toolkit outputs: `<params.output_dir>/outputs/`
information: key columns for joining files are indicated in parentheses
*Note: `original_id` refers to the sequence ID output by geNomad, `uhvdb_id` refers to the renamed UHVDB sequences*
### preprocess
*.spring (NA)
### assemble
*.contigs.fa.gz (>sample_id_megahit_id)
### classify
new_mq_plus_viruses.fna.gz (>`original_id`)
new_mq_plus_classify.tsv.gz (seq_name)
### hqfilter
checkv_db_*/ (>`original_id`)
new_hqfilter.tsv.gz (contig_id - joins `original_id`)
new_hq_viruses.fna.gz (>`original_id`)
### hcfilter
new_hq_hc_viruses.fna.gz (>`original_id`)
new_hcfilter.tsv.gz (`contig_id`)
### dereplicate
new_seqhasher.fna.gz (>`original_id`)
hq_hc_viruses_seqhasher.tsv.gz (`original_id`)
new_hq_hc_viruses.fna.gz (>`uhvdb_id`)
hq_hc_viruses.fna.gz (>`uhvdb_id`)
new_hq_hc_viruses_mapping.tsv.gz (`original_id` & `uhvdb_id`)
new_uhvdb_classify.tsv.gz (`uhvdb_id`)
new_uhvdb_hcfilter.tsv.gz (`uhvdb_id`)
new_uhvdb_hqfilter.tsv.gz (`uhvdb_id`)
### genomovars_cluster
hq_hc_genomovars_gani.tsv.gz (1st & 2nd columns - joins `uhvdb_id`)
hq_hc_genomovars_info.tsv.gz (`uhvdb_id` $ `uhvdb_id`)
new_hq_hc_genomovars_reps.fna.gz (>`uhvdb_id`)
old_hq_hc_genomovars_reps.fna.gz (>`uhvdb_id`)
### species_cluster
hq_hc_species_gani.tsv.gz (1st & 2nd columns - joins `uhvdb_id`)
new_hq_hc_species_reps.fna.gz (>`uhvdb_id`)
old_hq_hc_species_reps.fna.gz (>`uhvdb_id`)
hq_hc_species_info.tsv.gz (`uhvdb_id`)
### taxonomy
new_genomovars_ictv_normscore.tsv.gz (1st column - joins `uhvdb_id`)
new_genomovars_ictv_taxonomy.tsv.gz (`uhvdb_id`)
### phisthost
new_genomovars_phist.tsv.gz (`uhvdb_id`)  
new_genomovars_phisthost.tsv.gz (`uhvdb_id`)
### cripsrhost
new_genomovars_spacerextractor.tsv.gz (`uhvdb_id`)
new_genomovars_crisprhost.tsv.gz (`uhvdb_id`)
### function
*Note: `protein_id` refers to the protein ID output by pyrodigal-gv, `hash` refers to the proteins hash*
hq_hc_virus_genomovars_prothash.tsv.gz (`protein_id` & `hash`)
new_proteins.faa.gz (>`hash`)
new_proteins_bakta.tsv.gz (#Sequence Id - joins `hash`)
new_proteins_foldseek.tsv.gz (1st column - joins `hash`)
new_proteins_interproscan.tsv.gz (1st column - joins `hash`)
new_proteins_card.tsv.gz (1st column - joins `hash`)
new_proteins_vfdb.tsv.gz (1st column - joins `hash`)
new_proteins_defensefinder.tsv.gz (hit_id - joins `hash`)
new_proteins_pharokka.tsv.gz (ID - joins `hash`)
new_proteins_phold.tsv.gz (cds_id - joins `hash`)
new_proteins_empathi.csv.gz (1st column - joins `hash`)
### lifestyle
new_genomovars_bacphlip.tsv.gz (1st column - joins `uhdvb_id`)
new_genomovars_lifestyle.tsv.gz (`uhvdb_id`)
### aaicluster
hq_hc_species_proteinsimilarity.tsv.gz (1st & 2nd columns - joins `uhdvb_id`)
hq_hc_species_aai_clusters.tsv.gz (`uhvdb_id`)


## UHVDB release files: `<params.output_dir>/uhdvb_<params.new_release_id>/`
### Core files (most important for users)
information: key columns (containing sequence & protein IDs) are indicated

uhvdb_genomovars_reps.fna.gz (>`uhvdb_id`)
uhvdb_species_reps.fna.gz (>`uhvdb_id`)
uhdvb_proteins.faa.gz (>`hash`)

### Unfinished core files
uhvdb_metadata.tsv.gz (`uhdvb_id`)
uhvdb_clusters.tsv.gz (`uhdvb_id`)
uhvdb_species.reps.syldb (`uhdvb_id`)
uhvdb_functions.tsv.gz (`hash`)

### Accessory files
checkv_db_*/ (checkv_db_${params.new_release_id}/)
uhvdb_seqhasher.tsv.gz (`original_id`)
uhvdb_mapping.tsv.gz (`original_id` & `uhvdb_id`)
uhvdb_unique.fna.gz (>`uhvdb_id`)
uhvdb_classify.tsv.gz (`uhvdb_id`)
uhvdb_hqfilter.tsv.gz (`uhvdb_id`)
uhvdb_hcfilter.tsv.gz (`uhvdb_id`)
uhvdb_genomovars_gani.tsv.gz (1st & 2nd columns - joins `uhdvb_id`)
uhvdb_genomovars_info.tsv.gz (`uhvdb_id` $ `uhvdb_id`)
uhvdb_species_gani.tsv.gz (1st & 2nd columns - joins `uhdvb_id`)
uhvdb_species_info.tsv.gz (`uhvdb_id` $ `uhvdb_id`)
uhvdb_ictv_proteinsimilarity.tsv.gz (1st column - joins `uhdvb_id`)
uhvdb_ictv_taxonomy.tsv.gz (`uhvdb_id`)
uhvdb_phist.tsv.gz (`uhvdb_id`)
uhvdb_phisthost.tsv.gz (`uhvdb_id`)
uhvdb_spacerextractor.tsv.gz (`uhvdb_id`)
uhvdb_crisprhost.tsv.gz (`uhvdb_id`)
uhdvb_bakta.tsv.gz (#Sequence Id - joins `hash`)
uhdvb_card.tsv.gz (1st column - joins `hash`)
uhdvb_defensefinder.tsv.gz (hit_id - joins `hash`)
uhdvb_empathi.csv.gz (1st column - joins `hash`)
uhdvb_foldseek.tsv.gz (1st column - joins `hash`)
uhdvb_interproscan.tsv.gz (1st column - joins `hash`)
uhvdb_pharokka.tsv.gz (ID - joins `hash`)
uhdvb_phold.tsv.gz (cds_id - joins `hash`)
uhvdb_prothash.tsv.gz (`protein_id` & `hash`)
uhdvb_vfdb.tsv.gz (1st column - joins `hash`)
uhdvb_lifestyle.tsv.gz (`uhvdb_id`)
uhvdb_aaicluster_proteinsimilarity.tsv.gz (1st & 2nd columns - joins `uhdvb_ud`)
uhdvb_aaicluster.tsv.gz (`uhvdb_id`)

### Unfinished accessory files
samplesheet.csv.gz ()

