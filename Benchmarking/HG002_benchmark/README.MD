## Commands and scripts used to perform HG002 benchmark for  
**“Scalable and comprehensive somatic variant calling using DRAGEN”**

1. **Downsampling HG002 500× BAM to 80× using Sambamba**

   ```bash
   sambamba view -t 24 -s 0.16 -l 1 -f bam <input> -o hg002_illumina.80x.bam
   sambamba index -t 24 hg002_illumina.80x.bam

   samtools sort -n -@ 24 -o hg002_illumina.80x.name.bam hg002_illumina.80x.bam
   samtools index hg002_illumina.80x.name.bam

2. **Extracting reads and realigning with BWA-MEM2**
  ```samtools fastq -@ 24 -n \
  -1 hg002_illumina.80x.name.R1.fastq.gz \
  -2 hg002_illumina.80x.name.R2.fastq.gz \
  -0 /dev/null -s /dev/null \
  hg002_illumina.80x.name.bam

bwa-mem2 mem -t 16 -v 2 -T 20 -a -Y grch38_genome_mainchrs_bwa.fa -K 10000000 \
  -R "@RG\tID:lib1\tLB:lib1\tSM:HG002\tPL:illumina\tPU:unit1" \
  hg002_illumina.80x.name.R1.fastq.gz \
  hg002_illumina.80x.name.R2.fastq.gz \
| samtools view -@ 16 -b \
| samtools sort -@ 16 -o hg002_illumina.80x.name.realigned.bam
 ```

```grch38_genome_mainchrs_bwa.fa``` is the GRCh38 human genome reference containing only the main chromosome assemblies, with all alternative contigs, unplaced scaffolds, and decoy sequences removed.
