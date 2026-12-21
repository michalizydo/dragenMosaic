#!/bin/bash
# This script generates the HapMap mix benchmark set by combining the GIAB benchmark datasets for HG005, HG001 and HG002
# The final benchmark VCF file contains the germline as well as mosaic variants. The mosaic variants are tagged at MOSAIC

#Download the GIAB VCF and BED (skip these steps if already downlaoded)
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.bed

wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed

wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
wget https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.bed


# GIAB high-confidence regions
HG001_bed="HG001_GRCh38_1_22_v4.2.1_benchmark.bed"
HG002_bed="HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
HG005_bed="HG005_GRCh38_1_22_v4.2.1_benchmark.bed"

# GIAB benchmark sets
HG001_vcf="HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
HG002_vcf="HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
HG005_vcf="HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"

# Intersect HG001, HG002 and HG005 GIAB high confidence BED regions
bedtools intersect -a $HG001_bed -b $HG002_bed \
   | bedtools intersect -a stdin -b $HG005_bed > GIAB_HG001_02_05.bed

bedtools intersect -a $HG001_bed -b $HG002_bed \
   | bedtools intersect -a stdin -b $HG005_bed > GIAB_HG001_02_05.bed

# Merge the VCFs and extract the bi_allelics only

bcftools merge $HG001_vcf $HG002_vcf $HG005_vcf \
   | bcftools view -m2 -M2 -v snps,indels \
   | python3 annotate.py \
   | bcftools view -Oz -o merged_HG001_02_05_biallelic.vcf.gz --write-index

# Merge the VCFs and extract the multi_allelics only
bcftools merge $HG001_vcf $HG002_vcf $HG005_vcf | bcftools view -m3 -v snps,indels -Oz -o merged_HG001_02_05_multiallelic.vcf.gz --write-index

# Generate the BED regions that exclude multi-allelic sites

bedtools subtract -a GIAB_HG001_02_05.bed -b merged_HG001_02_05_multiallelic.vcf.gz > GIAB_highconfidence_HG001_02_05.bed

# Extract the VCFs from the BED regions
# bcftools view -R GIAB_highconfidence_HG001_02_05.bed -Oz -o benchmark_HG001_02_05.vcf.gz merged_HG001_02_05_biallelic.vcf.gz --write-index
