# UHVDB/toolkit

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
<summary><h3>UHVDB Update Subworkflows<h3></summary>

1. PREPROCESS
> Reads are downloaded using [xsra](https://github.com/arcinstitute/xsra), preprocessed with [fastp](https://github.com/opengene/fastp), human reads are removed with [deacon](https://github.com/bede/deacon), and reads are compressed using [spring](https://github.com/shubhamchandak94/SPRING)
2. ASSEMBLE
> Read sets from the same co-assembly group are concatenated and assembled using [megahit](https://github.com/voutcn/MEGAHIT)
3. CLASSIFY
> Assemblies are length filtered (>= 2 Kbp) with [seqkit](https://github.com/shenwei356/seqkit) and run through [geNomad](https://github.com/apcamargo/genomad). Then, sequences having a virus score < 0.7, no assigned ICTV class, or  < 10 Kbp (for Caudoviricetes) are removed. Inoviridae-specific filters (no minimum virus score and length between 4.5 - 12.5 Kbp) are also used.
>
> After geNomad filtering, sequences are run through [CheckV](https://bitbucket.org/berkeleylab/checkv/src/master/), and only sequences with an AAI-completeness >= 50%, a kmer frequency <= 1.2, and an AAI-completeness <= 150% are retained.
>
> After CheckV filtering, sequences are run through [viralVerify](https://github.com/ablab/viralVerify), and results from geNomad, CheckV, and viralVerify results are combined to assign a hybrid score to each sequence (>= 2: confident virus; 0-1: uncertain virus; < 0: non-viral).
4. HQFILTER
> DTR viruses (confident and uncertain) have their DTRs trimmed using [tr-trimmer](https://github.com/apcamargo/tr-trimmer), then are dereplicated and aligned to CheckV's database using [vClust](https://github.com/refresh-bio/vclust). Then, sequences representing a novel species (< 95% ANI or < 85% AF) are added to CheckV's database.
>
> After updating CheckV's database with novel DTRs, CheckV is re-run on all viruses. Only high-quality viruses (>= 90% AAI-completeness) are retained. 
5. HCFILTER
> High-quality viruses characterized as "uncertain" are searched against geNomad's database of virus and plasmid hallmark genes using [HMMER](https://github.com/EddyRivasLab/hmmer). Only sequences having >= 3 virus hallmarks and 0 plasmid hallmarks are retained.

6. DEREPLICATE

7. 
8. ANICLUSTER
9. AAICLUSTER
10. TAXONOMY
11. CRISPRHOST
12. PHISTHOST
13. FUNCTION
14. LIFESTYLE
15. UPDATE

</details>


<details>
<summary><h3>Analysis Subworkflows<h3></summary>

1. REFERENCEANALYZE
2. ASSEMBLYANALYZE

</details>

## Quick Start

1. Install micromamba
```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```

3. Create a Nextflow environment
```bash
micromamba create -n nextflow -c conda-forge -c bioconda nextflow=25.10.4 -y
```

5. Run the test profile
```bash
nextflow run UHVDB/toolkit -profile <institute/singularity>,test_update
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

For more details and further functionality, please refer to the [usage documentation](docs/usage.md) and the [parameter documentation](docs/parameters.md). **TO BE UPDATED**

## Pipeline output

For more details about the output files and reports, please refer to the [output documentation](docs/output.md). **TO BE UPDATED**

## Future goals

### Low-hanging fruit (days to weeks to implement)
- Add human-environment HQ+ viruses from [metaVR](https://doi.org/10.1093/nar/gkaf1283) and [VIRE](https://doi.org/10.1093/nar/gkaf1225) to UHVDB
- Add co-assembly functionality to ASSEMBLYANALYZE and benchmark recovery vs single-sample assembly
- Add detected bacterial species to CoverM alignment
- Add instrain/profile + inStrain/compare within co-assembly groups
- Run iPHoP on genomovar reps without a PHIST/spacer host
- Use vCONTACT3 for taxonomic classification
- Add DGRscan (ideally a more efficient Python3 version)
- Add DefenseFinder and dbAPIs to protein annotations
- Add Docker/mamba/conda functionality to pipeline

### Stretch goals (weeks to months to implement)
- Add RNA viruses to UHVDB
    - Class-specific clustering and annotation
- Investigate genomovar-level profiling
    - sylph (to prescreen contained genomovars) + CoverM (to determine breadth of coverage)
- Investigate other signals of virus activity
   - Number of virus hallmarks/structural genes and their dN/dS relative to known active viruses (https://www.nature.com/articles/s41586-025-09614-7)
   - Presence of CRISPR spacer in short reads targeting UHVDB virus or assembled virus (https://doi.org/10.1101/2025.06.12.659409 )
   - Presence of a virus species (or genomovar) in a highly-enriched dataset (https://doi.org/10.1101/2024.02.19.580813)
- Add nf-tests to pipeline

## Contributions and Support

If you would like to contribute to this pipeline, please see the [`CONTRIBUTING.md`](.github/CONTRIBUTING.md) file. **TO BE UPDATED**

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
