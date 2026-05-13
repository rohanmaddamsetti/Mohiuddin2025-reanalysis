#!/usr/bin/env bash

## assemble-genomes.sh by Rohan Maddamsetti.
## This shell script does a bunch of genome assembly tasks using breseq and gdtools.
## COMMENT OUT all tasks that don't need to be done.
## Potential TODO: rewrite this task and re-script these tasks using SnakeMake.


################################################################################
## assemble the ancestral genome using the E. coli K-12 MG1655 reference genome.

#breseq -o ../results/WT_genome -r ../data/GCF_000005845.2_ASM584v2_genomic.gbff ../data/WT_R1_001.fastq.gz

################################################################################
## apply mutations in the ancestral WT genome, to the K-12 MG1655 reference genome.

## apply mutations in the ancestral B30+A18 (pUC) genome, RM6-176-18, to the NEB5-alpha-NZ_CP017100.gb reference genome.
#gdtools APPLY -o ../results/WT_genome.gff3 -f GFF3 -r ../data/GCF_000005845.2_ASM584v2_genomic.gbff ../results/WT_genome/output/output.gd

################################################################################
## now, test the new reference, by re-mapping reads.

#breseq -o ../results/remapped-WT_genome -r ../results/WT_genome.gff3 ../data/WT_R1_001.fastq.gz

################################################################################
## now assemble evolved mixed population samples with respect to their ancestor.
## set the minimum Phred score threshold for base quality to be 30, and polymorphic sites must have at least 4 reads on each strand supporting the mutation.
## Only allow 5 max mismatches between the read and the reference.


#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S1 -r ../results/WT_genome.gff3 ../data/S1_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S2 -r ../results/WT_genome.gff3 ../data/S2_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S3 -r ../results/WT_genome.gff3 ../data/S3_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S4 -r ../results/WT_genome.gff3 ../data/S4_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S5 -r ../results/WT_genome.gff3 ../data/S5_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S6 -r ../results/WT_genome.gff3 ../data/S6_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S7 -r ../results/WT_genome.gff3 ../data/S7_R1_001.fastq.gz

#breseq -j 8 -p --polymorphism-minimum-variant-coverage-each-strand 4 -b 30 --maximum-read-mismatches 5 -o ../results/S8 -r ../results/WT_genome.gff3 ../data/S8_R1_001.fastq.gz







