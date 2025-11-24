#!/usr/bin/env bash
outdir=bed_inputs
mkdir -p "$outdir"

for vcf in *mutec.vcf.gz; do
    sample=$(basename "$vcf" .mutec.vcf.gz)
    bcftools query -f '%CHROM\t%POS0\t%POS\t%REF\t%ALT\t'"$sample"'\n' "$vcf" \
        > "$outdir/${sample}.bed"
done
