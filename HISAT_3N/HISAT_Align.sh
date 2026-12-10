#!/bin/bash

base_id=$1

tar -xvzf HISAT_genome.tar.gz

hisat-3n -p 8 \
    -x HISAT_genome/GCF_016920845.1_GAculeatus_UGA_version5_genomic \ # Replace with your reference
    -1 ${base_id}_R1_001_val_1.fq.gz \
    -2 ${base_id}_R2_001_val_2.fq.gz \
    --base-change C,T --no-spliced-alignment \
  | samtools sort -@ 8 -o ${base_id}_HISAT.bam -

samtools index ${base_id}_HISAT.bam
