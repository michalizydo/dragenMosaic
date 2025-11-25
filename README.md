
Somatic variant benchmark generation and evaluations
=====================================================

This repository contains all the analysis details of the somatic benchmark set generation and the evaluation on that benchmark in addition to [GIAB mosaic benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.00/GRCh38/SNV/) and YUCM exome somatic benchmark. We utilized DRAGEN for scalable somatic variant calling and evaluated its performance by comparing it with other tools, including [MosaicForecast](https://github.com/parklab/MosaicForecast), [DeepMosaic](https://github.com/XiaoxuYangLab/DeepMosaic), and [DeepSomatic](https://github.com/google/deepsomatic).

Files and directories
=====================

The following directories contain all the detailed analysis used in the paper 

- HapMap_Mix_Benchmark: Detailed descriptions on how the benchmark dataset for hapmap mix with HG001, HG002 and HG005 samples were generated.
- Benchmarking: This contains the detailed instructions and scripts on benchmarking evaluations of different tools.
- MSA_brains: Somatic analysis of MSA brain samples with single cell sequencing datasets and the WGS bulk datasets. All the scripts and analysis steps are included in this folder.
- README.md: 
  

