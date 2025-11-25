Commands and scripts used to analyse Multiple System Atrophy brain data 

1. DRAGEN calling

2. Bulk DRAGEN calls were separated into germline and mosaic variants by VAF=0.15:
  bcftools view -i FMT/AF[0]>0.15 -Oz -o 
