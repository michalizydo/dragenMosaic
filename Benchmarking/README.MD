Benchmarking DRAGEN and other mosaic callers.

This repository contains code and workflows for benchmarking mosaic variant callers on deep whole-genome sequencing data, 
comparing DRAGEN (including 500× high-sensitivity mode) against tools such as MosaicForecast, DeepMosaic, and DeepSomatic
across multiple truth sets and sample types. We quantify sensitivity, precision, and F1 across variant allele frequency 
bins down to ultra-low VAF, and characterize caller-specific error profiles and trade-offs.

All callers except DRAGEN and DeepSomatic require variant calling using GATK (v4.2.5) Mutect2 single-mode, prior to annotating the 
resulting variant calls for possible mosaicism:

\tjava -jar gatk-package-4.2.5.0-local.jar Mutect2 -R grch38_genome_mainchrs_bwa.fa -I <input_bam> -O <output>.vcf.gz

where grch38_genome_mainchrs_bwa.fa is GRCh38 Human reference genome fasta file, without alternative contigs.

