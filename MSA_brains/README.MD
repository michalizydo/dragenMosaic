Commands and scripts used to analyse Multiple System Atrophy brain data 

1. DRAGEN calling

2. Bulk DRAGEN calls were separated into germline and mosaic variants by VAF=0.15:
Germline:  bcftools view -i FMT/AF[0]>0.15 -Oz -o <output.germline.vcf.gz> input.vcf.gz
Mosaic: bcftools view -i FMT/AF[0]<=0.15 -Oz -o <output.mosaic.vcf.gz> input.vcf.gz

Since majority of the variants, especially mosaic ones were flagged by DRAGEN for low depth, no PASS filtering was applied.
