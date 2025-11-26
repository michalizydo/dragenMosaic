
samtools view -@ 24 -F 0x100 -b $1 | samtools sort -@ 24 -o $(basename -s .bam $1).primary.sorted.bam
samtools index $(basename -s .bam $i).primary.sorted.bam

