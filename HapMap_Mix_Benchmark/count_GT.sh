# This script counts the MOSAIC benchmark variants based on the GTs of HG001 and HG002
# It takes the benchmark VCF i.e. benchmark_HG001_02_05.vcf.gz and generates the following output
# Count	  HG001	 HG002
# 728016	./.	   0/1
# 691317	0/1	   ./.
# 325334	0/1	   0/1
# 114508	1/1	   0/1
# 103556	0/1	   1/1
# 97750	    1/1	   ./.
# 91409	    ./.	   1/1
# 84770	    1/1	   1/1

{
  printf "Count\tHG001\tHG002\n"
  zgrep -v "^#" benchmark_HG001_02_05.vcf.gz | grep "MOSAIC" | awk -F'\t' '
  BEGIN{OFS="\t"}

  # Normalize genotypes:
  # - convert phased | to /
  # - turn 1/0 into 0/1 (and in general sort a/b so smaller first)
  function norm(gt, a, n1, n2, t) {
    gsub(/\|/, "/", gt)

    if (gt ~ /^[0-9.]+\/[0-9.]+$/) {
      split(gt, a, "/")
      if (a[1]=="." || a[2]==".") return "./."
      n1 = a[1] + 0
      n2 = a[2] + 0
      if (n1 > n2) { t=a[1]; a[1]=a[2]; a[2]=t }
      return a[1] "/" a[2]
    }
    return gt
  }

  {
    info=$8
    g1="NA"; g2="NA"

    if (match(info, /HG001:[^ ;]+/)) { s=substr(info,RSTART,RLENGTH); sub(/^HG001:/,"",s); g1=s }
    if (match(info, /HG002:[^ ;]+/)) { s=substr(info,RSTART,RLENGTH); sub(/^HG002:/,"",s); g2=s }

    g1 = norm(g1)
    g2 = norm(g2)

    cnt[g1 OFS g2]++
  }

  END{
    for (k in cnt) print cnt[k], k
  }' | sort -nr
}
