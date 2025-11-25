
java -jar gatk-package-4.2.5.0-local.jar Mutect2 -R grch38_genome_mainchrs_bwa.fa -I $1 -O $(basename -s .bam $1).mutec.vcf.gz


