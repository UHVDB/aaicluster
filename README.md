# UHVDB/toolkit

[![Cite Publication](https://img.shields.io/badge/Cite%20Us!-Cite%20Publication-orange)](https://doi.org/10.64898/2026.05.01.722327)
[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.19831611-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.19831611)
[![Get help on Slack](http://img.shields.io/badge/slack-uhvdb-4A154B?labelColor=000000&logo=slack)](https://join.slack.com/t/uhvdb/shared_invite/zt-3x7msmig7-T1QMnbuZe2RAf_FBNIj_qg)


> [!WARNING]
> UHVDB/toolkit is under active development and external testing. Only only singularity/Apptainer are currently supported. Stay tuned for an improved codebase, documentation, and Conda/Mamba/Docker functionality!



## Introduction
**UHVB/toolkit** is a Nextflow pipeline for updating and utilizing the Unified Human Virome Database (UHVDB).

> UHVDB is a database containing 617,815 unique, high-quality viruses from human metagenomes that have been:
> - clustered
> - annotated with ICTV taxonomy
> - assigned predicted hosts
> - classified as temperate or virulent
> - functionally annotated
>
> The UHVDB/toolkit enables users to update UHVDB with new virus sequences. Additionally, the UHVDB/toolkit utilizes UHVDB to taxonomically profile viruses in shotgun metagenomes with sylph, and uses CoverM to ensure high breadth of virus coverage.

## Databases

### Current database
| URL | Release     |  Description           | Total | Unique | Genomovars | Species | Genera | Families | Proteins | Unique proteins |
|-----|-------------|------------------------|-------|--------|------------|---------|--------|----------|----------|-----------------|
| https://zenodo.org/records/19831612 | 5.0.0 | Adds viruses from cystic fibrosis (CF) related MAGs and metagenome assemblies | 816,318 | 617,815 | 535,799 | 206,289 | 43,125 | 1,446 | 35,366,004 | 15,539,600 |

<details>
<summary><h3>Database history<h3></summary>

| URL | Release     |  Description           | Total | Unique | Genomovars | Species | Genera | Families | Proteins | Unique proteins |
|-----|-------------|------------------------|-------|--------|------------|---------|--------|----------|----------|-----------------|
| NA | 4.0.0 | Adds viruses from human airway, urogenital, and skin metagenome assemblies. | 760,806 | 575,497 | 508,382 | 199,442 | 41,354 | 1,444 | 33,738,652 | 15,139,316 |
| NA | 3.0.0 | Adds viruses from 9 pre-existing human virus databases. | 562,910 | 405,961 | 362,846 | 144,742 | 34,920 | 1,247 | 24,756,438 | 1,0948,333 |
| NA | 2.0.0 | Adds HQ+ uncertain viruses from UHGV. | 204,088 | 181,979 | 158,727 | 54,296 | 18,885 | 839 | 11,589,486 | 4,972,070 |
| NA | 1.0.0 | Initial release of UHVDB created from UHGV HQ+ confident viruses. | 201,324 | 179,392 | 156,387 | 53,595 | 18,547 | 815 | 1,1195,711 | 4,911,827 |

</details>

## Pipeline Summary
Below is a schematic overview of the UHVDB toolkit, followed by a brief explanation of each workflow in the toolkit.

![UHVDB toolkit schematic](assets/uhvdb-diagram.png)

<details>
<summary><h3>UHVDB Update Subworkflow Descriptions<h3></summary>

1. PREPROCESS
> - Reads are downloaded using [xsra](https://github.com/arcinstitute/xsra), preprocessed with [fastp](https://github.com/opengene/fastp), human reads are removed with [deacon](https://github.com/bede/deacon), and reads are compressed using [spring](https://github.com/shubhamchandak94/SPRING)
2. ASSEMBLE
> - Read sets from the same co-assembly group are concatenated and assembled using [megahit](https://github.com/voutcn/MEGAHIT)
3. CLASSIFY
> - Assemblies are length filtered (>= 2 Kbp) with [seqkit](https://github.com/shenwei356/seqkit) and run through [geNomad](https://github.com/apcamargo/genomad). Then, sequences having a virus score < 0.7, no assigned ICTV class, or  < 10 Kbp (for Caudoviricetes) are removed. Inoviridae-specific filters (no minimum virus score and length between 4.5 - 12.5 Kbp) are also used.
> - After geNomad filtering, sequences are run through [CheckV](https://bitbucket.org/berkeleylab/checkv/src/master/), and only sequences with an AAI-completeness >= 50%, a kmer frequency <= 1.2, and an AAI-completeness <= 150% are retained.
> - After CheckV filtering, sequences are run through [viralVerify](https://github.com/ablab/viralVerify), and results from geNomad, CheckV, and viralVerify results are combined to assign a hybrid score to each sequence (>= 2: confident virus; 0-1: uncertain virus; < 0: non-viral).
4. HQFILTER
> - DTR viruses (confident and uncertain) have their DTRs trimmed using [tr-trimmer](https://github.com/apcamargo/tr-trimmer), then are dereplicated and aligned to CheckV's database using [vClust](https://github.com/refresh-bio/vclust). Then, sequences representing a novel species (< 95% ANI or < 85% AF) are added to CheckV's database.
> - After updating CheckV's database with novel DTRs, CheckV is re-run on all viruses. Only high-quality viruses (>= 90% AAI-completeness) are retained. 
5. HCFILTER
> - High-quality viruses characterized as "uncertain" are searched against geNomad's database of virus and plasmid hallmark genes using [HMMER](https://github.com/EddyRivasLab/hmmer). Only sequences having >= 3 virus hallmarks and 0 plasmid hallmarks are re-classified as "confident" viruses.
6. DEREPLICATE
> - High-quality, confident viruses are dereplicated into unique sequences with [seq-hasher](https://github.com/apcamargo/seq-hasher). Sequences sharing a hash with a previous UHVDB sequence are not analyzed any further, while new sequences are assigned a new ID with the pattern `UHVDB-*`.
> - Pairwise alignments for all new and previous unique UHVDB sequences are performed with vClust. Only alignments with >= 99.5% ANI and 100% AF are retained, and input into [MCL](https://github.com/micans/mcl) for genomovar clustering. The longest DTR is selected as the genomovar representative. When no DTR is present, the sequences with the most CheckV viral genes (tiebreaker being the closest to CheckV's expected length) is chosen as the representative.
7. ANICLUSTER
> - Pairwise alignments for all new and previous genomovar representatives are performed with vClust, filtered to retain only those with >= 95% ANI and 85% AF, and cluster into species with MCL. Representatives are chosen in the same manner as for genomovars.
8. AAICLUSTER
> - ORFs are predicted from species representatives using [pyrodigal-gv](https://github.com/althonos/pyrodigal-gv). Then, pairwise alignments for all proteins from new and old species representatives are performed with [DIAMOND](https://github.com/bbuchfink/diamond).
> - Self-scores are calculated by summing the bitscores from all self-alignments. Protein similarity values are calculated by dividing the summed bitscore for a genome pair by the self score.
> - All pairwise protein similarity values >= 5.5 are input into MCL to cluster the dataset at the family level. Then, intra-family genome pairs are filtered to only those having >= 32% protein similarity, which are then clustered at the subfamily level. This is repeated for the genus (65% protein similarity) and subgenus (80% protein similarity) levels.
9. TAXONOMY
> - ICTV sequences are downloaded using [ICTVtaxablast](https://github.com/ICTV-Virus-Knowledgebase/ICTVtaxablast) and ORFs are predicted with pyrodigal-gv.
> - ORFs are predicted from UHVDB genomovar representatives and aligned to ICTV ORFs using DIAMOND. Protein similarity values are calculated as described in the AAICLUSTER subworkflow.
> - The taxonomy of the ICTV genome with the highest protein similarity is assigned to each genomovar representative if the protein similarity.
10. CRISPRHOST
> - CRISPR spacers from the [VIRE](https://spire.embl.de/vire/) are aligned to UHVDB genomovar representatives using [SpacerExtractor](https://code.jgi.doe.gov/SRoux/spacerextractor) requiring <= 1 mismatch across the length of the spacer.
> - Then, the lowest host rank having >= 70% agreement across all CRISPR connections is identified.
11. PHISTHOST
> - MAGs from human samples in [mOTUs-DB](https://motus-db.org) and isolates assigned to the same genera as these MAGs are searched for genomovar representative containment using [PHIST](https://github.com/refresh-bio/PHIST)
> - Then, the lowest host rank having >= 70% agreement across all PHIST connections is identified.
12. FUNCTION
> - ORFs from all genomovar representatives are predicted using pyrodigal-gv.
> - To link proteins to UniProt/InterPro IDs, these ORFs are annotated using [Bakta](https://github.com/oschwengers/bakta) with an additional DIAMOND search against [UniRef50](https://www.uniprot.org/help/uniref) representatives having a virus taxonomy. ORFs having < 30% AAI or < 80% bidirectional coverage to a Bakta/UniRef50 protein, are searched against [BFVD](https://bfvd.foldseek.com), the [viral Alphafold database](https://vad.atkinson-lab.com), and [vFOLD](https://vogdb.org) using [foldseek](https://github.com/steineggerlab/foldseek). ORFs having a foldseek bidirectional coverage < 90% are run through [InterProScan](https://github.com/ebi-pf-team/interproscan)
> - To link proteins to phage-specific functions, all ORFs are analyzed using [pharokka](https://github.com/gbouras13/pharokka). Those unannotated by pharokka are run through [Phold](https://github.com/gbouras13/phold). Additionally, all ORFs are run through [EmPATHi](https://huggingface.co/AlexandreBoulay/EmPATHi).
13. LIFESTYLE
> - Unique sequences are designated as integrated or unintegrated using geNomad and CheckV. Then, [BACPHLIP](https://github.com/adamhockenberry/bacphlip) is run on all genomovar representatives. Finally, each genomovar representative is analyzed for the presence of an integration-related PHROG/EmPATHi protein.
14. UPDATE
> - Outputs from all subworkflows and the prior UHVDB release are combined into one metadata and one protein annotations file. These files, along with the unique genome and protein sequences are output into a new release directory.

</details>


<details>
<summary><h3>Analysis Subworkflow Descriptions<h3></summary>

1. REFERENCEANALYZE
> - Reads are taxonomically profiled using [sylph](https://github.com/bluenote-1577/sylph), with UHVDB and GTDB species representatives as references. Then, reads are aligned to detected UHVDB genomes using [CoverM](https://github.com/wwood/CoverM).
> - For each sample, UHVDB species activity confidence tiers are assigned using a random forest classifier with only features not requiring assembly (i.e. breadth of coverage, BACPHLIP virulent score, a DTR representative... etc)
2. ASSEMBLYANALYZE
> - Reads are aligned to their associated assemblies and analyzed for prophage excision/circularization with [mVIRs](https://github.com/SushiLab/mVIRs). Then, elevated prophage coverage is determined using [PropagAtE](https://github.com/AnantharamanLab/PropagAtE) with the same assembly-read pairs.
> - Assemblies are linked to UHVDB species by aligning all assemblies to UHVDB species representatives with vClust.
> - For each sample, UHVDB species activity confidence tiers are assigned using a random forest classifier with assembly-specific features included (i.e. assembled DTR, mVIRs excision, PropagAtE prophage-to-host ratio... etc)

</details>

## Quick Start

1. Install micromamba
```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```

3. Create and activate a Nextflow environment
```bash
micromamba create -n nextflow -c conda-forge -c bioconda nextflow=25.10.4 -y
micromamba activate nextflow
```

3. Run the `test_analyze` profile to test updating UHVDB with the UHVDB/toolkit.

*Navigate to a directory with at least 10GB of disk available*
```bash
# activate nextflow environment
micromamba activate nextflow

# create a new directory where disk is available
# (<target_dir> = a new directory; i.e. `/gscratch/pedslabs_hoffman/carsonjm/TEST/`)
mkdir -p <target_dir>

# navigate to a new directory
cd <target_dir>

# run the pipeline 
# `singularity` can be replaced with an institutional profile (i.e. `uw_hyak`)
nextflow run UHVDB/toolkit -profile singularity,test_analyze -latest
```

4. Run the `test_update` profile to test adding viruses to UHVDB.
```bash
nextflow run UHVDB/toolkit -profile singularity,test_update -latest
```


## User Guides for the UHVDB/toolkit

This section will lay out how to use the UHVDB/toolkit to 1) update UHVDB 2) analyze metagenomes with UHVDB

> [!WARNING]
> Adding new sequences to UHVDB will be very compute intensive. Only do this if you have access to an HPC. Our team is planning to update UHVDB periodically, particularly when other virus databases are released.

<details>
<summary><h3>User guide for updating UHVDB<h3></summary>
    
1. Create an input samplesheet
> This step can be variable. For example, if you want to mine a pre-existing virus database FASTA and add those sequences to UHVDB, the samplesheet can be as simple as:
>
> ```csv
> sample,source_db,db_type,body_site,project,group,biosample,acc,fastq_1,fastq_2,fna
> uhgv,UHGV,Database,Gut,uhgv,uhgv,,,,https://portal.nersc.gov/UHGV/genome_catalogs/uhgv_hq_plus.fna.gz
> ```
>
> However, for mining thousands of metagenomes, things can get much more complicated. These [example scripts](/assets/scripts/mining-setup-scripts.ipynb) can be used as inspiration, and the samplesheet will likely look something like this:
> 
> ```csv
> sample,source_db,db_type,body_site,project,group,biosample,acc,fastq_1,fastq_2,fna
> SRR16355214,LOGAN,Assembly,,uhvdb_update,uhvdb_update,,,,,s3://logan-pub/c/SRR16355214/SRR16355214.contigs.fa.zst
> SRR17255824,LOGAN,Assembly,,uhvdb_update,uhvdb_update,,,,,s3://logan-pub/c/SRR17255824/SRR17255824.contigs.fa.zst
> SRR18707710,LOGAN,Assembly,,uhvdb_update,uhvdb_update,,,,,s3://logan-pub/c/SRR18707710/SRR18707710.contigs.fa.zst
> SAMEA3914866,SPIRE,Assembly,,uhvdb_update,uhvdb_update,,,,,https://spire.embl.de/download_assembly/SAMEA3914866
> SAMEA3914864_1,SPIRE,Assembly,,uhvdb_update,uhvdb_update,,,,,https://spire.embl.de/download_assembly/SAMEA3914864
> SAMEA3914864_2,SPIRE,Assembly,,uhvdb_update,uhvdb_update,,,,,https://spire.embl.de/download_assembly/SAMEA3914864
> ERZ1022850,ENA,Assembly,Gut,uhvdb_update,uhvdb_update,,,,,https://ftp.sra.ebi.ac.uk/vol1/sequence/ERZ102/ERZ1022850/contig.fa.gz
> ERZ1022851,ENA,Assembly,,uhvdb_update,uhvdb_update,,,,,https://ftp.sra.ebi.ac.uk/vol1/sequence/ERZ102/ERZ1022851/contig.fa.gz
> ERZ1022855,ENA,Assembly,,uhvdb_update,uhvdb_update,,,,,https://ftp.sra.ebi.ac.uk/vol1/sequence/ERZ102/ERZ1022855/contig.fa.gz
> SAMD00002817,ATB,Assembly,,uhvdb_update,uhvdb_update,,,,,s3://allthebacteria-assemblies/SAMD00002817.fa.gz
> SAMD00003131,ATB,Assembly,,uhvdb_update,uhvdb_update,,,,,s3://allthebacteria-assemblies/SAMD00003131.fa.gz
> SAMN35363042,ATB,Assembly,Skin,uhvdb_update,uhvdb_update,,,,,s3://allthebacteria-assemblies/SAMN35363042.fa.gz
> .
> .
> .
> <thousands of rows here>
> ```

2. Create an institutional config file
> To run this pipeline on an HPC, you should make an institutional profile. This file will specify the executor, queue, partition... etc that Nextflow will use on your HPC. We provide an [example profile](./conf/institutions/uw_hyak.config), and many more examples can be found on [nf-core](https://github.com/nf-core/configs/tree/master/conf).

3. Run the pipeline
> After creating the samplesheet and config file, you can run the update pipeline as follows:
> ```bash
> nextflow run UHVDB/toolkit \
> -r main \
> -latest \
> -c <path_to_config_file> \
> --input <path_to_samplesheet> \
> --output_dir <path_to_output_dir> \
> --db_dir <path_to_where_databases_will_be_stored> \
> --run_update
> ```
> This command will automatically download databases + Singularity/Apptainer containers, and create the files for an updated UHVDB database!
>
**IF YOU HAVE ALREADY RUN THE PIPELINE, RE-USE THE EXISTING `--db_dir`, IT WILL SAVE A LOT OF TIME AND ~300 GB OF DISK!**

4. Ensure that all necessary output files have been created.
> The following files are required for a UHVDB release:
> 1. `<output_dir>/uhvdb/uhvdb_metadata.tsv.gz`:
> 2. `<output_dir>/uhvdb/uhvdb_unique_reps.fna.gz`:
> 3. `<output_dir>/uhvdb/uhvdb_protein_annotations.tsv.gz`:
> 4. `<output_dir>/uhvdb/uhvdb_protein.faa.gz`:
> 5. `<output_dir>/uhvdb/uhvdb_proteinsimilarity.tsv.gz`:
> 6. `<output_dir>/uhvdb/uhvdb_genomovars_gani.tsv.gz`:
> 7. `<output_dir>/uhvdb/uhvdb_species_gani.tsv.gz`:
>
> Intermediate output files created by this pipeline are stored in the `<output_dir>/outputs/` directory.

5. Request to add the updated database to the [UHVDB Zenodo community](https://zenodo.org/communities/uhvdb/records?q=&l=list&p=1&s=10&sort=newest)
> 1. Download the above UHVDB files locally (should be 20 - 30 GB)
> 2. Go to the [UHVDB Zenodo community](https://zenodo.org/communities/uhvdb/records?q=&l=list&p=1&s=10&sort=newest) *Create a Zenodo account if you do not have one*
> 3. Press the green `New upload` button
> 4. Add each UHVDB file via "Drag and drop" or the `Upload files` button.
> 5. Fill out metadata field to the best of your ability (These can be changed/fixed later)
> 6. Once the files have been uploaded and the fields filled out, press the blue `Submit for review` button
> 7. Send an email to `carsonjm@uw.edu`, post in the [Slack](https://join.slack.com/t/uhvdb/shared_invite/zt-3x7msmig7-T1QMnbuZe2RAf_FBNIj_qg), create a [GitHub issue](https://github.com/UHVDB/toolkit/issues/new/choose) in the UHVDB/toolkit, or all three to get an Administrator to review the request.

</details>

<details>
<summary><h3>User guide for metagenome analyses<h3></summary>

1. Create an input samplesheet
> To create an analysis samplesheet, you MUST have a sample ID and either FASTQ files or an SRA Run Accession ID (i.e. SRR16355214). *An assembly FASTA file can also be included if available.* Below is an example samplesheet.>
> ```csv
> sample,project,group,biosample,acc,fastq_1,fastq_2,fna
> N101S0,PRJNA530252,group1,SAMN11310208,SRR8834029,,,
> N101S1,PRJNA530252,group1,SAMN11310209,SRR8834030,,,
> N101S2,PRJNA530252,group1,SAMN11310210,SRR8834031,,,
> N101S3,PRJNA530252,group1,SAMN11310211,SRR8834032,,,
> N101S4,PRJNA530252,group1,SAMN11310212,SRR8834033,,,
> ```
> If you want to perform co-assembly or run inStrain compare on groups of sample, the `group` field must also be included.
>
> Do not be afraid to run large scale analyses (thousands of samples) with this pipeline. Reads downloaded from SRA are SPRING compressed, which enabled us to analyze ~2,000 airway metagenomes and store these reads using only ~150 GB of disk!
> 

2. Create an institutional config file
> To run this pipeline on an HPC, you should make an institutional profile. This file will specify the executor, queue, partition... etc that Nextflow will use on your HPC. We provide an [example profile](./conf/institutions/uw_hyak.config), and many more examples can be found on [nf-core](https://github.com/nf-core/configs/tree/master/conf).


3. Run the pipeline
> After creating the samplesheet and config file, you can run the analysis pipeline as follows:
> ```bash
> nextflow run UHVDB/toolkit \
> -r main \
> -latest \
> -c <path_to_config_file> \
> --input <path_to_samplesheet> \
> --output_dir <path_to_output_dir> \
> --db_dir <path_to_where_databases_will_be_stored> \
> --run_analyze
> ```
> This command will automatically:
> 1. download/preprocess reads
> 2. assemble reads and classify viral assemblies
> 3. taxonomically profile reads with sylph + CoverM
> 4. identify circularized/excised prophages with mVIRs
> 5. identify induced prophages with PropagAtE
> 6. Assign each detected species to an activity confidence tier (Precision values: No prediction = ~30%; Low = 50%; Medium= 75%; High = 90%)

4. Analyze the outputs
> After the pipeline has completed, the following files will be generated:

</details>

## Future goals

<details>
<summary><h3>In Progress<h3></summary>

- Add human-environment HQ+ viruses from [metaVR](https://doi.org/10.1093/nar/gkaf1283) and [VIRE](https://doi.org/10.1093/nar/gkaf1225) to UHVDB
- Add co-assembly functionality to ASSEMBLYANALYZE and benchmark recovery vs single-sample assembly

</details>

<details>
<summary><h3>Low-hanging Fruit (days - weeks)<h3></summary>

- Add detected bacterial species to CoverM alignment
- Add instrain/profile + inStrain/compare within co-assembly groups
- Add Pilea to estimate bacterial growth rate via peak-to-trough (PTR)
- Add iPHoP for genomovar reps not having a PHIST or spacer host prediction
- Use vCONTACT3 for taxonomic classification
- Add DGRscan (ideally a more efficient Python3 version)
- Add DefenseFinder and dbAPIs to protein annotations
- Add Docker/mamba/conda functionality to the entire pipeline
- Update pipeline to adhere to Nextflow 26.04 syntax
- Investigate genomovar-level profiling (use genomovar reps in sylph/CoverM instead of species reps)
- Update UHBDB to include HRGM2, HROM, and SPIRE genomes
    - Update GTDB taxonomic assignments to r232 with skani
 
</details>

<details>
<summary><h3>Ambitious Goals (weeks - months)<h3></summary>

- Add RNA viruses to UHVDB
    - ICTV Class-specific clustering and annotation workflows?
- Investigate other signals of virus activity
   - Number of virus hallmarks/structural genes and their dN/dS relative to known active viruses (https://www.nature.com/articles/s41586-025-09614-7)
   - Presence of CRISPR spacer in short reads targeting UHVDB virus or assembled virus (https://doi.org/10.1101/2025.06.12.659409 )
   - Presence of a virus species (or genomovar) in a highly-enriched dataset (https://doi.org/10.1101/2024.02.19.580813)
- Identify CRISPR spacers in all UHBDB genomes
- Make pipeline adhere to nf-core guidelines as closely as possible
- Add nf-tests to pipeline

</details>

## Contributions and Support

If you would like to contribute to this database/pipeline, please join the [Slack](https://join.slack.com/t/uhvdb/shared_invite/zt-3x7msmig7-T1QMnbuZe2RAf_FBNIj_qg), post in the [GitHub Discussions](https://github.com/UHVDB/toolkit/discussions), or create a [GitHub Issue](https://github.com/UHVDB/toolkit/issues).

## Credits

UHVDB/toolkit was originally written by [Carson Miller](https://github.com/CarsonJM) at the [University of Washington](https://www.washington.edu/).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file. **TO BE UPDATED**

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
