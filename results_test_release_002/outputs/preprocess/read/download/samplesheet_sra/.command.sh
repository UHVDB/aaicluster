#!/bin/bash -ue
### Download with xsra
xsra dump \
    SRR33973430 \
    --outdir SRR33973430/ \
    --split \
    --prefix SRR33973430_ \
    --compression g \
    --threads 4

if ls SRR33973430/SRR33973430_1.fq.gz 1> /dev/null 2>&1; then
    mv SRR33973430/*_0.fq.gz SRR33973430/SRR33973430_R1.fastq.gz
    mv SRR33973430/*_1.fq.gz SRR33973430/SRR33973430_R2.fastq.gz
    fastp_reads_in="--in1 SRR33973430/SRR33973430_R1.fastq.gz --in2 SRR33973430/SRR33973430_R2.fastq.gz"
    fastp_reads_out="--out1 SRR33973430_R1.fastp.fastq.gz --out2 SRR33973430_R2.fastp.fastq.gz"
    deacon_reads_in="SRR33973430_R1.fastp.fastq.gz SRR33973430_R2.fastp.fastq.gz"
    deacon_reads_out="--output SRR33973430_R1.deacon.fastq.gz --output2 SRR33973430_R2.deacon.fastq.gz"
    spring_input="SRR33973430_R1.deacon.fastq.gz SRR33973430_R2.deacon.fastq.gz"
    touch samplesheet_sra.read1
    touch samplesheet_sra.read2
else
    mv SRR33973430/*_0.fq.gz SRR33973430/SRR33973430.fastq.gz
    fastp_reads_in="--in1 SRR33973430/SRR33973430.fastq.gz"
    fastp_reads_out="--out1 SRR33973430.fastp.fastq.gz"
    deacon_reads_in="SRR33973430.fastp.fastq.gz"
    deacon_reads_out="--output SRR33973430.deacon.fastq.gz"
    spring_input="SRR33973430.deacon.fastq.gz"
    touch samplesheet_sra.read1
fi

### Run fastp
fastp \
    ${fastp_reads_in} \
    ${fastp_reads_out} \
    --json samplesheet_sra.fastp.json \
    --html samplesheet_sra.fastp.html \
    --thread 4 \
    --detect_adapter_for_pe

### Run deacon
deacon filter \
    --deplete \
    panhuman-1.k31w15.idx \
    ${deacon_reads_in} \
    ${deacon_reads_out} \
    --threads 4

rm -rf *.fastp.fastq.gz

### Run spring
spring \
    --compress \
    --input ${spring_input} \
    --num-threads 4 \
    --quality-opts ill_bin \
    --gzipped-fastq \
    --output-file samplesheet_sra.spring

### Cleanup
rm -rf samplesheet_sra*deacon*.fastq.gz *.fastp.html *.fastp.json SRR33973430/
