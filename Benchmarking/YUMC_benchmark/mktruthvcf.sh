#!/usr/bin/env bash
set -euo pipefail

POS=Positive_controls_hc.vcf
mkdir -p truth_per_sample

# Mixture → variant set mapping (from Suppl. Table 1 and original authors' code)
get_sets() {
  case "$1" in
    M1) echo "V1_|V2_" ;;
    M2) echo "V1_|V3_|V4_" ;;
    M3) echo "V1_|V3_|V5_" ;;
  esac
}

# Sample → mixture mapping
declare -A SAMPLE_MIX=(
  ["YUMC_SetA-M1-1"]="M1"
  ["YUMC_SetA-M1-5"]="M1"
  ["YUMC_SetA-M1-9"]="M1"
  ["YUMC_SetA-M2-9"]="M2"
  ["YUMC_SetA-M2-12"]="M2"
  ["YUMC_SetA-M3-2"]="M3"
  ["YUMC_SetA-M3-12"]="M3"
  ["YUMC_SetA-M3-13"]="M3"
)

echo "=== Building per-sample truthsets ==="

for SAMPLE in "${!SAMPLE_MIX[@]}"; do
    MIX=${SAMPLE_MIX[$SAMPLE]}
    REGEX=$(get_sets "$MIX")
    OUT="truth_per_sample/${SAMPLE}.truth.vcf"

    echo "[info] $SAMPLE ($MIX) → extracting sets: $REGEX"

    {
      echo "##fileformat=VCFv4.2"
      echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
      grep -E "$REGEX" "$POS" \
        | awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8}' \
        | sort -k1,1 -k2,2n | uniq
    } > "$OUT"

    bgzip -f "$OUT"
    tabix -f -p vcf "${OUT}.gz"
done


echo "[done] Truthsets written to truth_per_sample/"
