## Commands and scripts used to perform HG002 benchmark for
**“Scalable and comprehensive mosaic variant calling using DRAGEN”**

1. **Downsampling HG002 500× BAM to 80× using Sambamba**

   ```bash
   sambamba view -t 24 -s 0.16 -l 1 -f bam <input> -o hg002_illumina.80x.bam
   sambamba index -t 24 hg002_illumina.80x.bam

   samtools sort -n -@ 24 -o hg002_illumina.80x.name.bam hg002_illumina.80x.bam
   samtools index hg002_illumina.80x.name.bam
   ```

2. **Extracting reads and realigning with BWA-MEM2**

   ```bash
   samtools fastq -@ 24 -n -1 hg002_illumina.80x.name.R1.fastq.gz -2 hg002_illumina.80x.name.R2.fastq.gz -0 /dev/null -s /dev/null  hg002_illumina.80x.name.bam

   bwa-mem2 mem -t 16 -v 2 -T 20 -a -Y grch38_genome_mainchrs_bwa.fa -K 10000000 -R "@RG\tID:lib1\tLB:lib1\tSM:HG002\tPL:illumina\tPU:unit1" hg002_illumina.80x.name.R1.fastq.gz hg002_illumina.80x.name.R2.fastq.gz | samtools view -@ 16 -b | samtools sort -@ 16 -o hg002_illumina.80x.name.realigned.bam
   ```

   grch38_genome_mainchrs_bwa.fa is the GRCh38 human genome reference containing only the main chromosome assemblies, with all alternative contigs, unplaced scaffolds, and decoy sequences removed.

3. **Splitting alignments per chromosome**

   ```bash
   njobs=8  # max concurrent jobs

   for chr in $(samtools idxstats hg002_illumina.80x.name.realigned.bam | cut -f1 | grep -v '\*'); do
     samtools view -@ 3 -b hg002_illumina.80x.name.realigned.bam "$chr" -o "hg002_illumina.80x.name.realigned.${chr}.bam" &
     (( $(jobs -r | wc -l) >= njobs )) && wait -n
   done

   for i in hg002_illumina.80x.name.realigned.*.bam; do
     samtools index "$i"
   done
   ```

4. **Creating BAMs with only primary alignments (per chromosome)**

   ```bash
   samtools view -@ 24 -F 0x100 -b <input> | samtools sort -@ 24 -o <output>
   samtools index <output>
   ```

5. **Running Mutect2 (GATK v4.2.5.0) on per-chromosome BAMs (all alignments)**

   ```bash
   java -jar gatk-package-4.2.5.0-local.jar Mutect2 -R grch38_genome_mainchrs_bwa.fa  -I <input>  -O <output>
   ```

6. **mkfiles_dm.sh** was used to create helper files for DeepMosaic.

7. **deepmosaic.sh** was used to execute the first stage of DeepMosaic variant classification (deepmosaic-draw), following the instructions in the DeepMosaic GitHub repository.

8. **deepmosaic_part2.sh** was used to execute the second stage of DeepMosaic variant classification (deepmosaic-predict), following the instructions in the DeepMosaic GitHub repository.

9. **annotate_vcf.py** was used to add DeepMosaic annotations into VCF files previously created with Mutect2.

10. **Filtering DeepMosaic predictions with bcftools**

    ```bash
    bcftools view -i 'INFO/PRED!~"reference_homozygous" && INFO/PRED!=""' <input.vcf.gz> -Oz -o <output.vcf.gz>
    ```

    This removed untagged variants and calls predicted as reference homozygous.

11. **Filtering out variants predicted to be artifacts**
    GNU grep was used to remove variants classified as artifacts for the final callset (caller-specific filters).
```
grep -v artifact
```

12. **mkMFhelp.sh** was used to create MosaicForecast helper files.

13. **mosaicForecast_step1.sh** was run to extract MosaicForecast features, following the instructions in the MosaicForecast GitHub repository.

14. **mosaicForecast_step2.sh** was run to perform MosaicForecast mosaicism prediction, following the instructions in the MosaicForecast GitHub repository.

15. **addMFtag.py** was used to insert MosaicForecast predictions as an INFO tag into the Mutect2 VCFs.

16. **Filtering MosaicForecast tags**

    - Remove malformed tag `low-confidence:extra-high-coverage`:

      ```bash
      sed 's/;low-confidence:extra-high-coverage//g' <input.vcf> > <fixed.vcf>
      ```

    - Rename samples:

      ```bash
      bcftools reheader -s rename.txt -o renamed.vcf.gz original.vcf.gz
      ```

    - Remove non-classified calls (where MFtag=NA):

      ```bash
      zgrep -v "MFtag=NA" renamed.vcf.gz | bgzip -c > renamed.filtered.vcf.gz
      ```

17. **DRAGEN**  
  
DRAGEN runs were executed as per standard workflow.
   
18. DeepSomatic was ran using RunDS.sh script following the instructions in the DeepSomatic repository

19. **RTGtools v3.12.1** was used to compare each caller’s results with the GIAB truthset:

    ```bash
    rtgtool vcfeval --ref-overlap \
       -b HG002_GRCh38_MosaicSNVv1.1.vcf.gz \
       --bed-regions HG002_GRCh38_MosaicSNVv1.1.bed \
       -c HG002_Tool_vcf.gz> \
       -t grch38_genome_mainchrs_bwa.sdf \
       -o <output_dir> \
       --squash-ploidy
    ```
