awk '
BEGIN {
    FS=OFS="\t"
    print "HG001_GT", "HG002_GT", "TP_base", "TP_call_AF"
}

# =========================
# PASS 1: read call VCF ($2)
# Keep CALL=TP AND AF<=0.15
# =========================
FNR==NR {
    if ($0 ~ /^#/) next

    chr=$1
    pos=$2

    call=""
    sync=""
    n=split($8, info, ";")
    for (i=1; i<=n; i++) {
        if (info[i] ~ /^CALL=/) {
            split(info[i], a, "="); call=a[2]
        }
        if (info[i] ~ /^SYNC=/) {
            split(info[i], a, "="); sync=a[2]
        }
    }

    if (call!="TP" || sync=="") next

    # find AF index
    nfmt=split($9, fmt, ":")
    af_idx=0
    for (i=1; i<=nfmt; i++)
        if (fmt[i]=="AF") af_idx=i
    if (af_idx==0) next

    split($10, sm, ":")
    af=sm[af_idx]+0

    if (af <= 0.15)
        af_ok[chr":"pos":"sync]=1
    next
}

# =========================
# PASS 2: process baseline VCF ($1)
# =========================
{
    if ($0 ~ /^#/) next
    if ($0 !~ /MOSAIC/) next
    if ($0 !~ /BASE=TP/) next

    chr=$1
    pos=$2

    sync=""
    n=split($8, info, ";")
    for (i=1; i<=n; i++) {
        if (info[i] ~ /^SYNC=/) {
            split(info[i], a, "="); sync=a[2]
        }
    }
    if (sync=="") next

    key=chr":"pos":"sync
    if (!(key in af_ok)) next

    if (match($0,/HG001:([^ ;]+)/,a)) g1=a[1]
    if (match($0,/HG002:([^ ;]+)/,b)) g2=b[1]

    if (g1=="1/0") g1="0/1"
    if (g2=="1/0") g2="0/1"

    total[g1 FS g2]++
    afcnt[g1 FS g2]++
}

END {
    for (k in total) {
        split(k,f,FS)
        print f[1], f[2], total[k], afcnt[k]+0
    }
}
' \
<(zgrep -v '^#' "$2") \
<(zgrep -v '^#' "$1") \
| sort -k3,3nr
