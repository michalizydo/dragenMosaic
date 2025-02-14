# dragenMosaic

bcftools merge MSA2_merged_sorted.vcf.gz *fixedname.vcf.gz -o MSA2_all_merged.vcf.gz


gzip -c -d MSA2_all_merged.vcf.gz | grep "#\|FGT" | bgzip > MSA2_all_merged.FGT.vcf.gz

gzip -c -d MSA2_all_merged.vcf.gz | grep "#\|FGT" | grep "#\|NML" | bgzip > MSA2_all_merged.FGT_NML.vcf.gz

gzip -c -d MSA2_all_merged.FGT.vcf.gz | grep mosaic | bgzip > MSA2_all_merged.FGT.mosaic.vcf.gz

gzip -c -d MSA2_all_merged.vcf.gz | grep mosaic | grep "#\|FGT" | grep "#\|NML" | bgzip > MSA2_all_merged.FGT_NML.vcf.gz
