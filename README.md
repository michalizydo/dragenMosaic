# dragenMosaic

bcftools merge MSA2_merged_sorted.vcf.gz *fixedname.vcf.gz -o MSA2_all_merged.vcf.gz


gzip -c -d MSA2_all_merged.vcf.gz | grep "#\|FGT" > bgzip -c > MSA2_all_merged.FGT.vcf.gz

gzip -c -d MSA2_all_merged.vcf.gz | grep "#\|FGT" | grep "#\|NML" > bgzip -c > MSA2_all_merged.FGT_NML.vcf.gz
