#!/bin/bash
# This script takes the baseline.vcf.gz and calls.vcf.gz from the RTGtool output (when run with --output-mode annotate) and
# generates an updated baseline VCF file (baseline.with_callAF.vcf.gz) with observed AF values on call VCF. The SYNC tag was 
# used to compare the matching variants in both baseline and call VCF files.

awk '
BEGIN { FS=OFS="\t" }

# -------------------------
# PASS 1: call VCF
# store AF
# -------------------------
FNR==NR {
    if ($0 ~ /^#/) next

    chr=$1; pos=$2
    sync=""

    # locate AF index
    nfmt=split($9,fmt,":")
    af_idx=0
    for(i=1;i<=nfmt;i++)
        if(fmt[i]=="AF") af_idx=i
    if(af_idx==0) next

    split($10,sm,":")
    af=sm[af_idx]

    n=split($8,info,";")
    for(i=1;i<=n;i++)
        if(info[i] ~ /^SYNC=/){
            split(info[i],a,"="); sync=a[2]
        }

    if(sync!="")
        call_af[chr":"pos":"sync]=af
    next
}

# -------------------------
# PASS 2: baseline VCF
# append AF
# -------------------------
{
    if ($0 ~ /^#/) { print; next }

    chr=$1; pos=$2
    sync=""

    n=split($8,info,";")
    for(i=1;i<=n;i++)
        if(info[i] ~ /^SYNC=/){
            split(info[i],a,"="); sync=a[2]
        }

    key=chr":"pos":"sync
    if(sync!="" && key in call_af)
        $8 = $8 ";CALL_AF=" call_af[key]

    print
}
' \
<(zcat calls.vcf.gz) \
<(zcat baseline.vcf.gz) \
| bgzip > baseline.with_callAF.vcf.gz

tabix -p vcf baseline.with_callAF.vcf.gz
