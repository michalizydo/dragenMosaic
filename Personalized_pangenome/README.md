## Building a personalized pangenome 


We used the haplotype-resolved diploid assemblies to generate the personalized pangenome references. The [DRAGEN(v4.3.6) Pangenome VCF Builder App](https://www.illumina.com/products/by-type/informatics-products/basespace-sequence-hub/apps/dragen-pangenome-vcf-builder.html) takes the haplotype assemblies and GRCh38 reference as inputs and then generates a VCF file that contains the assembly-based SNV calls. This output VCF file is used in [DRAGEN(v4.3.6) Pangenome Reference Builder App](https://www.illumina.com/products/by-type/informatics-products/basespace-sequence-hub/apps/dragen-multigenome-reference-builder.html) to construct the personalized pangenome.

### Assemblies used

- HG002 cell line: T2T Q100 assemblies from [HPRC assemblies_release2_v1.0](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/assemblies_release2_v1.0.index.csv)
- HG002 blood: Assemblies generated using PacBio HiFi sequences with [HiFiasm(v0.25.0-r726)](https://github.com/chhylp123/hifiasm) assembly tool
- Blood tissues of three individuals from fertility clinic: Assemblies generated using PacBio HiFi sequences with HiFiasm

### Files and directories
- generate_pangenome.cmd: DRAGEN commands used for generating personalized pangenome
- run_dragen_with_personalized_pangenome.cmd: DRAGEN commands to run DRAGEN with personalized pangenome
- Scripts: This directory contains all the scripts used for evaluations of HG002 
