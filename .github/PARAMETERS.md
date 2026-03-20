# UHVDB/toolkit: Parameters

## Table of contents

- [Input/output options](#inputoutput-options)
- [Database configuration](#database-configuration)
- [Assembly options](#assembly-options)
- [Annotation options](#annotation-options)
- [Quality control options](#quality-control-options)
- [Clustering and classification](#clustering-and-classification)
- [Skip options](#skip-options)
- [Process resources](#process-resources)
- [Generic options](#generic-options)

## Input/output options

Define where the pipeline should find input data and save output data.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `input` | Path to comma-separated file containing information about the samples in the experiment. | `string` | - | Yes |
| `outdir` | The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure. | `string` | `./results` | Yes |
| `email` | Email address for completion summary. | `string` | - | No |
| `multiqc_title` | MultiQC report title. Printed as page header, used for filename if not otherwise specified. | `string` | - | No |

## Database configuration

Configure database locations and reference data.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `uhvdb_dir` | Path to UHVDB database directory containing reference sequences and metadata. | `string` | - | No |
| `bakta_db` | Path to Bakta database for bacterial genome annotation. | `string` | - | No |
| `checkv_db` | Path to CheckV database for viral contig quality assessment. | `string` | - | No |
| `genomad_db` | Path to geNomad database for virus identification. | `string` | - | No |
| `imgvr_db` | Path to IMG/VR database for viral sequence comparison. | `string` | - | No |

## Assembly options

Parameters for controlling sequence assembly.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `assembler` | Assembler to use for metagenomic assembly. Options: 'megahit', 'metaspades' | `string` | `megahit` | No |
| `min_contig_length` | Minimum contig length to retain after assembly (bp). | `integer` | `1000` | No |
| `coassembly` | Enable coassembly mode - samples with the same group will be assembled together. | `boolean` | `true` | No |

## Annotation options

Parameters for sequence annotation and gene prediction.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `skip_bakta` | Skip Bakta annotation for bacterial contigs. | `boolean` | `false` | No |
| `skip_prodigal` | Skip Prodigal gene prediction for viral contigs. | `boolean` | `false` | No |
| `genetic_code` | Genetic code to use for gene prediction (1-25). Default is 11 (bacterial/archaeal). | `integer` | `11` | No |

## Quality control options

Parameters for read and assembly quality control.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `skip_fastp` | Skip fastp quality trimming and filtering. | `boolean` | `false` | No |
| `fastp_min_length` | Minimum read length after trimming (bp). | `integer` | `50` | No |
| `fastp_cut_mean_quality` | Mean quality threshold for sliding window trimming. | `integer` | `20` | No |
| `skip_checkv` | Skip CheckV viral contig quality assessment. | `boolean` | `false` | No |

## Clustering and classification

Parameters for sequence clustering and taxonomic classification.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `ani_threshold` | Average Nucleotide Identity (ANI) threshold for clustering (0-1). | `float` | `0.95` | No |
| `af_threshold` | Alignment Fraction (AF) threshold for clustering (0-1). | `float` | `0.85` | No |
| `cluster_method` | Clustering method. Options: 'single', 'complete', 'average' | `string` | `single` | No |
| `skip_mmseqs` | Skip MMseqs2 clustering and taxonomy assignment. | `boolean` | `false` | No |

## Skip options

Parameters to skip specific pipeline steps.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `skip_qc` | Skip all QC steps (FastQC, MultiQC). | `boolean` | `false` | No |
| `skip_fastqc` | Skip FastQC read quality assessment. | `boolean` | `false` | No |
| `skip_multiqc` | Skip MultiQC report generation. | `boolean` | `false` | No |
| `skip_assembly` | Skip assembly step (use when providing pre-assembled contigs). | `boolean` | `false` | No |
| `skip_mapping` | Skip read mapping back to assemblies. | `boolean` | `false` | No |
| `skip_genomad` | Skip geNomad viral identification. | `boolean` | `false` | No |

## Process resources

Default resource allocations for pipeline processes. These can be overridden in custom config files.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `max_cpus` | Maximum number of CPUs that can be requested for any single job. | `integer` | `16` | No |
| `max_memory` | Maximum amount of memory that can be requested for any single job. | `string` | `128.GB` | No |
| `max_time` | Maximum amount of time that can be requested for any single job. | `string` | `240.h` | No |

## Generic options

Generic pipeline options.

| Parameter | Description | Type | Default | Required |
|-----------|-------------|------|---------|----------|
| `help` | Display help text. | `boolean` | `false` | No |
| `version` | Display version and exit. | `boolean` | `false` | No |
| `publish_dir_mode` | Method used to save pipeline results to output directory. Options: 'symlink', 'copy', 'link' | `string` | `copy` | No |
| `tracedir` | Directory to keep pipeline Nextflow logs and reports. | `string` | `${params.outdir}/pipeline_info` | No |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime. | `boolean` | `true` | No |
| `show_hidden_params` | Show all params when using `--help`. | `boolean` | `false` | No |
| `schema_ignore_params` | Comma-separated list of parameters to ignore in schema validation. | `string` | - | No |

---

## Notes

### Database Setup

Several databases are required for full pipeline functionality:

- **UHVDB**: Custom viral database (pipeline will build if not provided)
- **Bakta**: For bacterial annotation - download from [https://github.com/oschwengers/bakta](https://github.com/oschwengers/bakta)
- **CheckV**: For viral quality - download from [https://bitbucket.org/berkeleylab/checkv](https://bitbucket.org/berkeleylab/checkv)
- **geNomad**: For viral identification - download from [https://github.com/apcamargo/genomad](https://github.com/apcamargo/genomad)
- **IMG/VR**: For viral comparison - available from [https://img.jgi.doe.gov/vr](https://img.jgi.doe.gov/vr)

### Resource Recommendations

The pipeline can be resource-intensive depending on dataset size:

- **Small datasets** (<10 samples, <50M reads each): 8 CPUs, 32GB RAM
- **Medium datasets** (10-50 samples): 16 CPUs, 64GB RAM
- **Large datasets** (>50 samples or metagenomes): 32+ CPUs, 128GB+ RAM

Assembly and annotation are the most resource-intensive steps.

### Resuming Failed Runs

Nextflow supports resuming failed pipeline runs:

```bash
nextflow run UHVDB/toolkit -resume -profile docker --input samplesheet.csv
```

This will reuse cached results from successfully completed processes.
