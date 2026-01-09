zcat baseline.with_callAF.vcf.gz | awk '
BEGIN {
    FS=OFS="\t"
    print "HG001_GT", "HG002_GT", "EAF", "COUNT"
}

{
    line = $0

    # Required filters
    if (line !~ /BASE=TP/) next
    if (line !~ /MOSAIC/) next

    # Extract EAF
    if (match(line, /EAF=([0-9.]+)/, e) == 0) next
    eaf = e[1]

    # Extract OGT block
    if (match(line, /OGT=([^;]+)/, m) == 0) next
    ogt = m[1]

    hg001 = "0/0"
    hg002 = "0/0"

    # OGT is space-separated
    n = split(ogt, arr, " ")
    for (i = 1; i <= n; i++) {
        if (arr[i] ~ /^HG001:/) {
            split(arr[i], x, ":")
            hg001 = x[2]
        }
        else if (arr[i] ~ /^HG002:/) {
            split(arr[i], x, ":")
            hg002 = x[2]
        }
    }

    # Normalize genotypes
    if (hg001 == "./.") hg001 = "0/0"
    if (hg002 == "./.") hg002 = "0/0"
    if (hg001 == "1/0") hg001 = "0/1"
    if (hg002 == "1/0") hg002 = "0/1"

    key = hg001 OFS hg002 OFS eaf
    count[key]++
}

END {
    for (k in count)
        print k, count[k]
}
' | sort -k3,3g -k4,4nr
