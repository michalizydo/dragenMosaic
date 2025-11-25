Commands and scripts used to analyse Multiple System Atrophy brain data 

1. DRAGEN calling

2. Bulk DRAGEN calls were separated into germline and mosaic variants by VAF=0.15:
Germline:  bcftools view -i FMT/AF[0]>0.15 -Oz -o <output.germline.vcf.gz> input.vcf.gz
Mosaic: bcftools view -i FMT/AF[0]<=0.15 -Oz -o <output.mosaic.vcf.gz> input.vcf.gz

Since majority of the variants, especially mosaic ones were flagged by DRAGEN for low depth, no PASS filtering was applied.

3. Bulk files for germline calls were merged with corresponding forced bulk calls on single cells, for per-region brain analyses:
bcftools merge -o <output.vcf.gz> --force-samples --threads 6 <bulk.region.GERMLINE.vcf.gz> <sc1.vcf.gz> <sc2.vcf.gz> ....

4. For collective analysis, all bulk germline calls and single cell forced calls were merged together.

bcftools merge -o <output.vcf.gz> --force-samples --threads 6 <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz> ... <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> .... <sc1.region2.vcf.gz> <sc2.region2.vcf.gz>....

5. Similarly, bulk files for mosaic calls were merged with corresponding forced bulk calls on single cells, for per-region brain analyses. Additionally, corresponding bulk calls were merged:
bcftools merge -o <output.vcf.gz> --force-samples --threads 6 <bulk.region.MOSAIC.vcf.gz> <sc1.vcf.gz> <sc2.vcf.gz> .... <bulk.region.GERMLINE.vcf.gz>
 
6. For collective analysis, all bulk germline calls and single cell forced calls were merged together.

bcftools merge -o <output.vcf.gz> --force-samples --threads 6 <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz> ... <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> .... <sc1.region2.vcf.gz> <sc2.region2.vcf.gz>....

7. For mosaic collective analysis, all bulk mosaic calls and single cell forced calls were merged together, with corresponding germline calls added .

bcftools merge -o <output.vcf.gz> --force-samples --threads 6 <bulk.region1.MOSAIC.vcf.gz> <bulk.region2.MOSAIC.vcf.gz> ... <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> .... <sc1.region2.vcf.gz> <sc2.region2.vcf.gz>.... <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz>...

8. Per-region breakdown of variants and visualisations is generated with plot_perbrain_sc.py.

python plot_perbrain_sc.py <vcf_merged_bulk_sc>

9. Collective breakdown and upset plot between variants across a number of brain regions are generated with upset.py (for germline variants) or upset_mosaic.py (for mosaic variants). Additionally, to generate bulk-only upset plots across the brains, R_upset.R script is used (from a bcftools merge output of all bulk brain data: bcftools merge --force-samples -o <output.vcf.gz> <brain1.bulk.mosaic.vcf.gz> <brain2.bulk.mosaic.vcf.gz>...):

germline: python upset.py

mosaic: python upset_mosaic.py

Rscript R_upset.R input.vcf.gz output.png

10. To generate correlation plot between mosaic variant count and their VAF, vaf_corr.py is used (parameters can be tweaked inside the script, by default locked to the brains analysed)

python vaf_corr.py

11. vaf_by_tissue.R is used to plot VAF distribution of mosaic variants in relation to their presence of one or multiple analysed brain regions.

Rscript vaf_by_tissue.R input.vcf[.gz] output_base.png [box|violin]
