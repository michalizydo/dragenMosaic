Commands and scripts used to perform HG002 benchmark for Scalable and comprehensive somatic variant calling using DRAGEN

1. HG002 500x file was downsampled to 80x using Sambamba:
  sambamba view   -t 24 -s 0.16 -l 1 -f bam <input> -o hg002_illumina.80x.bam
  sambamba index -t 24 hg002_illumina.80x.bam
  samtools sort -n -@24 -o hg002_illumina.80x.name.bam hg002_illumina.80x.bam
  samtools index hg002_illumina.80x.name.bam 

2. Alignment was split per-chromosome
