Commands and scripts used to perform HG002 benchmark for Scalable and comprehensive somatic variant calling using DRAGEN

1. HG002 500x file was downsampled to 80x using Sambamba:
  sambamba view   -t 24 -s 0.16 -l 1 -f bam <input> -o hg002_illumina.80x.bam
  sambamba index -t 24 hg002_illumina.80x.bam
  samtools sort -n -@24 -o hg002_illumina.80x.name.bam hg002_illumina.80x.bam
  samtools index hg002_illumina.80x.name.bam 

2. After downsampling, the reads were extracted and realigned with BWA-MEM2:
  samtools fastq -@24 -n \
      -1 hg002_illumina.80x.name.R1.fastq.gz \
      -2 hg002_illumina.80x.name.R2.fastq.gz \
      -0 /dev/null -s /dev/null \
      hg002_illumina.80x.name.bam
  bwa-mem2 mem -t 16 -v 2 -T 20 -a -Y grch38_genome_mainchrs_bwa.fa -K 10000000  -R "@RG\\tID:lib1\\tLB:lib1\\tSM:HG002\\tPL:illumina\\tPU:unit1" hg002_illumina.80x.name.R1.fastq.gz hg002_illumina.80x.name.R2.fastq.gz | samtools view -@16 -b | samtools sort -@16 -o hg002_illumina.80x.name.realigned.bam

  grch38_genome_mainchrs_bwa.fa is the GRCh38 Human genome reference containing only main assemblies of chromosomes with all alternative contigs, unplaced scaffolds, and decoy sequences removed.

3. Alignments were split per-chromosome:
  njobs=8            # max concurrent jobs
  for chr in $(samtools idxstats hg002_illumina.80x.name.realigned.bam | cut -f1 | grep -v '\*'); do
    samtools view -@3 -b hg002_illumina.80x.name.realigned.bam "$chr" -o "hg002_illumina.80x.name.realigned.${chr}.bam" &
    (( $(jobs -r | wc -l) >= njobs )) && wait -n   
  done
  for i in hg002_illumina.80x.name.realigned.*.bam; do samtools index $i;done

4. For per-chromosome files, bams containing only primary alignments were extracted:
  samtools view -@ 24 -F 0x100 -b <input> | samtools sort -@ 24 -o <output>
  samtools index <output>

5. Mutect2 from GATK (v.4250) was ran on per-chromosome bams (containing all alignments):
  java -jar gatk-package-4.2.5.0-local.jar Mutect2 -R grch38_genome_mainchrs_bwa.fa -I <input> -O <output>

6. mkfiles_dm.sh script was used to create helper files for Deepmosaic.

7. deepmosaic.sh script was used to execute first stage of Deepmosaic variant classification (deepmosaic-draw),  according to instructions on their github.

8. deepmosaic_part2.sh script was used to execute the second stage of Deepmosaic variant classification (deepmosaic-predict),  according to instructions on their github.

9. annotate_vcf.py script was used to include DeepMosaic annotation into vcf files created prior with Mutect2.

10. bcftools view -i 'INFO/PRED!~"reference_homozygous" && INFO/PRED!=""'  was used to remove untagged and false-positive (reference) results.

11. GNU GREP was used to filter out variants predicted to be artifacts for final classification.

12. 
