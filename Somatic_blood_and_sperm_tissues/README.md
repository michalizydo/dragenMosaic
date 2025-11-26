## Somatic analysis of blood and sperm tissues from fertility samples

This contains all the detailed analysis of somatic variants found in the blood and sperm tissues of three individuals from the fertility clinic lab at Baylor College of Medicine. The analysis included the personalized pangenome construction from the blood assemblies and then DRAGEN calls for all tissue samples using the personalized pangenome.

### Building personalized pangenome
We used the haplotype-resolved diploid assemblies to generate the personalized pangenome references. The haplotype-resolved assemblies for each individual were generated using the PacBio HiFi data of their blood samples. The [DRAGEN(v4.3.6) Pangenome VCF Builder App](https://www.illumina.com/products/by-type/informatics-products/basespace-sequence-hub/apps/dragen-pangenome-vcf-builder.html) takes the haplotype assemblies and GRCh38 reference as inputs and then generates a VCF file that contains the assembly-based SNV calls. This output VCF file is used in [DRAGEN(v4.3.6) Pangenome Reference Builder App](https://www.illumina.com/products/by-type/informatics-products/basespace-sequence-hub/apps/dragen-multigenome-reference-builder.html) to construct the personalized pangenome.

### DRAGEN calls (mosaic mode enabled)
The DRAGEN (v4.4.1) was used to call both germline and somatic variants using the personalized pangenome. 

### Files and directories
- generate_pangenome.cmd: commands used to generate personalized pangenome
- run_DRAGEN.cmd: commands used to run DRAGEN
- scripts: This directory contains all the scripts used for analysis
