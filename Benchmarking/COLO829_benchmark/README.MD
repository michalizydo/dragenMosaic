# Commands and Scripts Used to Perform COLO829 Mosaic Benchmark

## 1. Alignment of sequencing reads (bwa-mem2)

```bash
bwa-mem2 mem -t 16 -v 2 -T 20 -a -Y grch38_genome_mainchrs_bwa.fa -K 10000000   -R "@RG	ID:lib1	LB:lib1	SM:COLO829	PL:illumina	PU:unit1"   <input.R1.fastq.gz> <input.R2.fastq.gz>   | samtools view -@ 16 -b   | samtools sort -@ 16 -o <output.bam>
```

## 2. Merging data across sequencing cells

```bash
samtools merge -@24 -o COLOmerged.bam <input*.bam>
```

## 3. Splitting alignments per chromosome

```bash
njobs=8  # max concurrent jobs

for chr in $(samtools idxstats hg002_illumina.80x.name.realigned.bam | cut -f1 | grep -v '\*'); do
  samtools view -@ 3 -b hg002_illumina.80x.name.realigned.bam "$chr"     -o "hg002_illumina.80x.name.realigned.${chr}.bam" &
  (( $(jobs -r | wc -l) >= njobs )) && wait -n
done

for i in hg002_illumina.80x.name.realigned.*.bam; do
  samtools index "$i"
done
```

## 4. Downsampling to 80× coverage

```bash
sambamba view -t 24 -s 0.14 -l 1 -f bam <input> -o <output>
sambamba index -t 24 <input>
```

## 5. Creating BAMs with only primary alignments (per chromosome)

```bash
samtools view -@ 24 -F 0x100 -b <input>   | samtools sort -@ 24 -o <output>
samtools index <output>
```

## 6. Running Mutect2 (GATK v4.2.5.0) on per-chromosome BAMs

```bash
java -jar gatk-package-4.2.5.0-local.jar Mutect2   -R grch38_genome_mainchrs_bwa.fa   -I <input>   -O <output>
```

## 7. DeepMosaic stage 1 (deepmosaic-draw)

```bash
./deepmosaic.sh
```

## 8. DeepMosaic stage 2 (deepmosaic-predict)

```bash
./deepmosaic_part2.sh
```

## 9. Adding DeepMosaic annotations to Mutect2 VCFs

```bash
python annotate_vcf.py
```

## 10. Filtering DeepMosaic predictions with bcftools

```bash
bcftools view -i 'INFO/PRED!~"reference_homozygous" && INFO/PRED!=""'   <input.vcf.gz> -Oz -o <output.vcf.gz>
```

## 11. Removing calls predicted as artifacts

```bash
grep -v artifact <input> > <filtered_output>
```

## 12. Creating MosaicForecast helper files

```bash
./mkMFhelp.sh
```

## 13. MosaicForecast feature extraction (step 1)

```bash
./mosaicForecast_step1.sh
```

## 14. MosaicForecast mosaicism prediction (step 2)

```bash
./mosaicForecast_step2.sh
```

## 15. Adding MosaicForecast tags to Mutect2 VCFs

```bash
python addMFtag.py
```

## 16. Filtering MosaicForecast tags

### Remove malformed tag

```bash
sed 's/;low-confidence:extra-high-coverage//g' <input.vcf> > <fixed.vcf>
```

### Rename samples

```bash
bcftools reheader -s rename.txt -o renamed.vcf.gz original.vcf.gz
```

### Remove unclassified calls (MFtag = NA)

```bash
zgrep -v "MFtag=NA" renamed.vcf.gz | bgzip -c > renamed.filtered.vcf.gz
```

## 17. DRAGEN

DRAGEN runs were executed as per standard workflow.

## 18. DeepSomatic

```bash
./RunDS.sh
```

## 19. Generating the COLO829 truthset (Park Lab)

```bash
awk -F'\t' '$10 > <range_start> && $10 <= <range_end>'   ../Step1_Validated_union_snv_VAF_RGN.VAF_added.txt
```

## 20. Convert truthset TSV → minimal VCF

```bash
./mkvcf.sh
```

## 21. RTGtools v3.12.1 evaluation

```bash
rtg vcfeval --ref-overlap   -b <truthset.vcf.gz>   -c <input_vcf.gz>   -t <reference_genome.sdf>   -o <output_dir>   --squash-ploidy
```
