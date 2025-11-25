1. mkplot2.py is used to create HG002 plots: FP counts and FP VAF distribution, with input and formatting parametes in lines 15-36:

python mkplot2.py 

(input for this script is the results of rtgtools vcfevel analyses of HG002, with germline HG002 variants removed via bedtools isec between fp.vcf.gz and GIAB HG002 germline variants: 
 https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz )

2. True-positive counts are plotted with plottp.py script (input for this script is the results of rtgtools vcfevel analyses of HG002, summary.txt files, defined in lines 23-29, with formatting in 13-19)

python plottp.py

3. YUMC sensitivity and FP VAF are generated with genplot_yumc.py, with parameters in lines 12-16:

python genplot_yumc.py

4. COLO829 DRAGEN HS 500x performance figure was plotted with plotcolo.py (with results from rtg_tools for relevant VAF bins inserted in lines 10-13):

python plotcolo.py
