awk '
BEGIN { FS=OFS="\t" }

# -------------------------
# PASS 1: baseline VCF
# store INFO
# -------------------------
FNR==NR {
    if ($0 ~ /^#/) next

    chr=$1; pos=$2
    sync=""

    n=split($8,info,";")
    for(i=1;i<=n;i++)
        if(info[i] ~ /^SYNC=/){
            split(info[i],a,"="); sync=a[2]
        }

    if(sync!="")
        base_info[chr":"pos":"sync]=$8
    next
}

# -------------------------
# PASS 2: call VCF
# append baseline INFO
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
    if (sync!="" && key in base_info)
        $8 = $8 ";BASEINFO=" base_info[key]

    print
}
' \
<(zcat baseline.vcf.gz) \
<(zcat calls.vcf.gz) \
| bgzip > call.with_baseinfo.vcf.gz

tabix -p vcf call.with_baseinfo.vcf.gz
