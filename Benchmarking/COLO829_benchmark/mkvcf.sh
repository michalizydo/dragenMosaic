#!/usr/bin/env bash
# mkvcf.sh  INPUT.txt  [SAMPLE]
in="$1"
sample="${2:-SAMPLE}"

awk -F'\t' -v sample="$sample" '
BEGIN{
  print "##fileformat=VCFv4.2";
  print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">";
  print "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" sample;
}
{
  split($1,a,":");
  if (length(a)!=4) next;  # skip malformed loci
  print a[1] "\t" a[2] "\t.\t" a[3] "\t" a[4] "\t.\tPASS\t.\tGT\t1/1";
}' "$in"
