## Commands and scripts used to analyse Multiple System Atrophy (MSA) brain data

### 1. DRAGEN calling

DRAGEN was used for primary variant calling on bulk brain and single-cell sequencing data (standard and forced-calling modes).

---

### 2. Splitting bulk DRAGEN calls into germline vs mosaic (VAF = 0.15)

Bulk DRAGEN calls were separated into germline and putative mosaic variants using a VAF threshold of 0.15:

```bash
# Germline (AF > 0.15)
bcftools view   -i 'FMT/AF[0] > 0.15'   -Oz -o <output.germline.vcf.gz>   input.vcf.gz

# Mosaic (AF ≤ 0.15)
bcftools view   -i 'FMT/AF[0] <= 0.15'   -Oz -o <output.mosaic.vcf.gz>   input.vcf.gz
```

Because the majority of variants—especially mosaic ones—were flagged by DRAGEN for low depth, no additional `FILTER=PASS`-based filtering was applied.

---

### 3. Per-region germline analysis: bulk + single-cell forced calls

For per-region analyses, bulk germline calls were merged with corresponding forced bulk calls from single cells:

```bash
bcftools merge   --force-samples   --threads 6   -o <region_merged.germline.bulk_sc.vcf.gz>   <bulk.region.GERMLINE.vcf.gz>   <sc1.vcf.gz> <sc2.vcf.gz> ...
```

---

### 4. Collective germline analysis: all bulk + single-cell forced calls

For collective germline analysis across all regions, all bulk germline calls and single-cell forced calls were merged together:

```bash
bcftools merge   --force-samples   --threads 6   -o <all_regions.germline.bulk_sc.vcf.gz>   <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz> ...   <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> ...   <sc1.region2.vcf.gz> <sc2.region2.vcf.gz> ...
```

---

### 5. Per-region mosaic analysis: bulk mosaic + single-cell forced + bulk germline

For mosaic per-region analyses, bulk mosaic calls were merged with forced single-cell calls and the corresponding bulk germline calls:

```bash
bcftools merge   --force-samples   --threads 6   -o <region_merged.mosaic.bulk_sc_plus_germline.vcf.gz>   <bulk.region.MOSAIC.vcf.gz>   <sc1.vcf.gz> <sc2.vcf.gz> ...   <bulk.region.GERMLINE.vcf.gz>
```

---

### 6. Collective germline analysis (alternative description)

For completeness, collective germline analysis across all regions was also performed by merging all bulk germline calls with all single-cell forced calls:

```bash
bcftools merge   --force-samples   --threads 6   -o <all_regions.germline.bulk_sc.vcf.gz>   <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz> ...   <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> ...   <sc1.region2.vcf.gz> <sc2.region2.vcf.gz> ...
```

(Use either this or Step 4 in your README/Methods, depending on how you prefer to describe it.)

---

### 7. Collective mosaic analysis: bulk mosaic + single-cell forced + germline

For collective mosaic analyses, all bulk mosaic calls and single-cell forced calls were merged together, and the corresponding germline calls were added:

```bash
bcftools merge   --force-samples   --threads 6   -o <all_regions.mosaic.bulk_sc_plus_germline.vcf.gz>   <bulk.region1.MOSAIC.vcf.gz> <bulk.region2.MOSAIC.vcf.gz> ...   <sc1.region1.vcf.gz> <sc2.region1.vcf.gz> ...   <sc1.region2.vcf.gz> <sc2.region2.vcf.gz> ...   <bulk.region1.GERMLINE.vcf.gz> <bulk.region2.GERMLINE.vcf.gz> ...
```

---

### 8. Per-region breakdown and visualisation

Per-region variant breakdowns and visualisations (bulk + single-cell) were generated using `plot_perbrain_sc.py`:

```bash
python plot_perbrain_sc.py <vcf_merged_bulk_sc>
```

---

### 9. Collective breakdown & Upset plots (germline and mosaic)

Collective breakdowns and Upset plots across brain regions were generated using:

- `upset.py` for germline variants  
- `upset_mosaic.py` for mosaic variants  

Additionally, to generate **bulk-only** Upset plots across brains, `R_upset.R` was used on a merged bulk-only VCF:

```bash
# Merge all bulk brain mosaics (example)
bcftools merge   --force-samples   -o <all_brains.bulk.mosaic.vcf.gz>   <brain1.bulk.mosaic.vcf.gz> <brain2.bulk.mosaic.vcf.gz> ...

# Germline Upset
python upset.py

# Mosaic Upset
python upset_mosaic.py

# Bulk-only Upset
Rscript R_upset.R input.vcf.gz output.png
```

---

### 10. Correlation between mosaic variant counts and VAF

Correlation plots between mosaic variant counts and their VAF were generated using `vaf_corr.py`  
(script parameters are set internally to the brains analysed):

```bash
python vaf_corr.py
```

---

### 11. VAF distribution by tissue / brain region

`vaf_by_tissue.R` was used to plot VAF distributions of mosaic variants in relation to their presence in one or multiple brain regions:

```bash
Rscript vaf_by_tissue.R   input.vcf[.gz]   output_base.png   [box|violin]
```

`[box|violin]` selects the plot type (boxplot or violin plot).

---

### 12. Mosaic variant density heatmaps

Mosaic variant density heatmaps across brains were generated using `plotVAF.py`.  
To avoid rare outliers introduced by `bcftools merge`, we restricted bulk VAF to ≤ 0.15:

```bash
python plotVAF.py   <input_vcf1> <input_vcf2>   --n-bulks bulk_samples_vcf1 bulk_samples_vcf2   --max-bulk-vaf 0.15   --png-out <output_prefix>
```

---

### 13. SBS mutation spectra

SBS (single base substitution) spectra were generated with `spectra_v2.R`.  
Input and output files are specified in lines 21–22 of the script:

```bash
Rscript spectra_v2.R
```

---

### 14. Cosine similarity between SBS spectra

Cosine similarity between SBS spectra and the corresponding similarity heatmap were generated with `cosine.R`.  
Input and output are defined in lines 15–16 of the script:

```bash
Rscript cosine.R
```
