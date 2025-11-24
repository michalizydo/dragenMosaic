#!/usr/bin/env bash
set -euo pipefail

POS=Positive_controls_hc.vcf
NEG_GERM=Negative_controls_germline.vcf
NEG_NONVAR=Negative_controls_nonvariant.vcf.gz
EXOME=Exome-Agilent_V6.bed

echo "=== Building YUMC high-confidence BED ==="

# Convert positives → BED (0-based)
awk 'BEGIN{OFS="\t"} !/^#/ {print $1, $2-1, $2}' "$POS" \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > positives.bed

# Convert germline negatives → BED
awk 'BEGIN{OFS="\t"} !/^#/ {print $1, $2-1, $2}' "$NEG_GERM" \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > neg.germ.bed

# Convert nonvariant negatives → BED
gzip -c -d "$NEG_NONVAR" \
  | awk 'BEGIN{OFS="\t"} !/^#/ {print $1, $2-1, $2}' \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > neg.nonvar.bed

# Merge all negatives
cat neg.germ.bed neg.nonvar.bed \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > negatives.merged.bed

# Subtract negatives from positives
bedtools subtract \
  -a positives.bed \
  -b negatives.merged.bed \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > hc.minusNegatives.bed

# Restrict to exome capture (optional but matches what you used)
bedtools intersect \
  -a hc.minusNegatives.bed \
  -b "$EXOME" \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > hc.minusNegatives.EXOMEv6.bed

echo "[done] High-confidence BED written to: hc.minusNegatives.EXOMEv6.bed"
