SRA_LIST=$1
SRA_DIR="./sra"
FASTQ_DIR="./fastq"

mkdir -p "$SRA_DIR" "$FASTQ_DIR"

while read -r ACC; do
  echo "=== Processing $ACC ==="

  # Step 1: Prefetch into ./sra
  echo "-> Prefetching $ACC into $SRA_DIR"
  prefetch "$ACC" --output-directory "$SRA_DIR" --max-size 300G

  # Step 2: Convert to FASTQ
  SRA_FILE=$(find "$SRA_DIR" -name "${ACC}.sra")
  echo "-> Converting $SRA_FILE to FASTQ"
  fasterq-dump "$SRA_FILE" \
    --split-files \
    -O "$FASTQ_DIR"

  # Step 3: Compress FASTQ files
  echo "-> Compressing FASTQs"
  if command -v pigz >/dev/null 2>&1; then
    pigz -p 12 "$FASTQ_DIR/${ACC}"_*.fastq
  else
    gzip "$FASTQ_DIR/${ACC}"_*.fastq
  fi

  # Step 4: Delete .sra file
  echo "-> Deleting $SRA_FILE"
  rm -f "$SRA_FILE"

  echo "=== Done: $ACC ==="
  echo
done < "$SRA_LIST"
