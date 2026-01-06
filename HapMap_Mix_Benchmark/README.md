HapMap Mix of three samples 
============================

DNA from three individuals is mixed into a single sample with proportions of HG005:HG001:HG002::60:2:1
- HG005: 95.2%
- HG001: 3.2%
- HG002: 1.6%

Using NIST GIAB germline SNV benchmark sets, we created a germline+somatic benchmark for this mixed sample.

Files and scripts
=====

All steps are semi-automated in a script file.

- `README.md` - this file
- `script_benchmark.sh` - script that creates the benchmark set and high confidence bed file
- `annotate.py`  - an annotation script used in the above script to make a merged sample column 
- The benchmark VCF and high confidence BED regions are available here [https://zenodo.org/records/18164491](https://zenodo.org/records/18164491)
- `count_GT.sh` - This script generates the count of benchmark variants based on GTs of HG001 and HG002
  
Details
=======

Source benchmark sets
-----------------
- HG001: https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/
- HG002:https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/
- HG005:https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/

Steps
---------
1. Intersect HG001, HG002 and HG005 GIAB high confidence BED regions
2. Merge the VCFs and extract the bi-allelics only
3. Generate the BED regions that exclude multi-allelic sites
4. Extract the VCFs from the BED regions
