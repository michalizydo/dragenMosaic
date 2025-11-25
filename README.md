
Somatic variant benchmark generation and evaluations
=====================================================

This repository contains all the analysis details of the somatic benchmark set generation and the evaluation on that benchmark in addition to GIAB mosaic benchmark and YUCM exome somatic benchmark. We used DRAGEN for scalabale somatic variants callings and also evaluated its performance by comapring with other tools such as DeepMosaic, MosaicForecast, DeepSomatic.

Directory details
=================

All steps are semi-automated in a script file.

-  - this file
- script_benchmark.sh - script that creates the benchmark set and high confidence bed file
- annotate.py  - an annotation script used in the above script to make a merged sample column 
- The benchmark VCF and high confidence BED regions are available here https://zenodo.org/uploads/17663037
  
Details
=======

Source benchmark sets
---------------------

Scalable and comprehensive somatic variant calling using DRAGEN

This repository contains scripts and instruction on analyses perfomed to support results presented in "Scalable and comprehensive somatic variant calling using DRAGEN" paper.


1. Benchmarking:
  Detailed instructions on how to reproduce benchmarking section of the paper
