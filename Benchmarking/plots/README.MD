## Commands and scripts used for HG002 and cell-line benchmarking

1. `mkplot2.py` is used to create HG002 plots: false-positive (FP) counts and FP VAF distributions. Input and formatting parameters are specified in lines 15–36 of the script:

```bash
python mkplot2.py
```

The input to this script is the output of `rtg vcfeval` analyses of HG002, with germline HG002 variants removed via `bedtools isec` between `fp.vcf.gz` and the GIAB HG002 germline benchmark VCF:

`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`

2. True-positive counts are plotted with the `plottp.py` script. The input for this script is the set of `rtg vcfeval` `summary.txt` files for HG002, with input files defined in lines 23–29 and plot formatting specified in lines 13–19:

```bash
python plottp.py
```

3. YUMC sensitivity and FP VAF distributions are generated with `genplot_yumc.py`, with script parameters (e.g. input files, labels, VAF bins) defined in lines 12–16:

```bash
python genplot_yumc.py
```

4. The COLO829 DRAGEN HS 500× performance figure is generated with `plotcolo.py`, with `rtg vcfeval` results for relevant VAF bins inserted in lines 10–13 of the script:

```bash
python plotcolo.py
``` 
