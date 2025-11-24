Commands and scripts used to perform COLO829 mosaic benchmark

1. Alignment of sequencing reads with bwa-mem2

bwa-mem2 mem -t 16 -v 2 -T 20 -a -Y grch38_genome_mainchrs_bwa.fa -K 10000000 -R "@RG\tID:lib1\tLB:lib1\tSM:COLO829\tPL:illumina\tPU:unit1" <input.R1.fastq.gz> <input.R2.fastq.gz> | samtools view -@ 16 -b | samtools sort -@ 16 -o <output.bam>

2. Merging of data across each sequencing cell

samtools merge -@24 -o COLOmerged.bam <input*.bam>

3. Splitting alignments per chromosome

njobs=8  # max concurrent jobs

for chr in $(samtools idxstats hg002_illumina.80x.name.realigned.bam | cut -f1 | grep -v '\*'); do
  samtools view -@ 3 -b hg002_illumina.80x.name.realigned.bam "$chr" -o "hg002_illumina.80x.name.realigned.${chr}.bam" &
  (( $(jobs -r | wc -l) >= njobs )) && wait -n
done

for i in hg002_illumina.80x.name.realigned.*.bam; do
  samtools index "$i"
done

4. Downsampling to 80x

sambamba view -t 24 -s 0.14 -l 1 -f bam <input> -o <output>
sambamba index -t 24 <input>

5. Creating BAMs with only primary alignments (per chromosome)
  samtools view -@ 24 -F 0x100 -b <input> | samtools sort -@ 24 -o <output>
  samtools index <output>

6. Running Mutect2 (GATK v4.2.5.0) on per-chromosome BAMs (all alignments)

java -jar gatk-package-4.2.5.0-local.jar Mutect2 -R grch38_genome_mainchrs_bwa.fa  -I <input>  -O <output>

**mkfiles_dm.sh** was used to create helper files for DeepMosaic.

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
   
18. DeepSomatic was ran using RunDS.sh script following the instructions in the DeepSomatic repository

19. To generate the truthset, GNU awk was used to filter the overall truthset file (Step1_Validated_union_snv_VAF_RGN.VAF_added.txt) provided by the github (https://github.com/parklab/SMaHT_SNV_COLO829BLT50_HAPMAP) associated with the original preprint (10.1101/2025.10.13.681545):

  awk -F'\t' '$10 > <range_start> && $10<= <range_end> ' ../Step1_Validated_union_snv_VAF_RGN.VAF_added.txt

20. Truthset data in TSV was converted to a minimal VCF format to assure compatibility with RTGtools with mkvcf.sh. 

21. **RTGtools v3.12.1** was used to compare each caller’s results with the GIAB truthset:

    ```bash
    rtgtool vcfeval --ref-overlap -b <truthset.vcf.gz> -c <input_vcf.gz> -t <reference_genome.sdf>  -o <output_dir> --squash-ploidy
    ```
