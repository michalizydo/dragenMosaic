
Somatic variant benchmark generation and evaluations
=====================================================
This repository provides a complete, end-to-end description of how the somatic benchmark sets were generated and how DRAGEN somatic calls were rigorously evaluated against those benchmarks. It includes the full workflow used to create the HapMap-mix somatic benchmark, as well as comparative evaluations using the [GIAB mosaic benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.00/GRCh38/SNV/) and the YUCM exome somatic benchmark.

A central focus of this repository is the construction of high-confidence somatic variant benchmark datasets and the assessment of DRAGEN’s scalable somatic variant calling performance. We benchmark [DRAGEN](https://www.illumina.com/products/by-type/informatics-products/dragen-secondary-analysis.html) extensively and compare its accuracy and sensitivity against other leading tools, including [MosaicForecast](https://github.com/parklab/MosaicForecast), [DeepMosaic](https://github.com/XiaoxuYangLab/DeepMosaic), and [DeepSomatic](https://github.com/google/deepsomatic).


Files and directories
=====================

The following directories contain all the detailed analysis used in the paper 

- **HapMap_Mix_Benchmark:** Detailed documentation of the benchmark dataset generation for HapMap mixture experiments involving the HG001, HG002, and HG005 samples.
- **Benchmarking:** Contains all scripts, instructions, and workflows related to benchmark evaluations, including comparisons of DRAGEN with other somatic variant callers.
- **MSA_brains:** Somatic analysis of MSA brain samples integrating single-cell sequencing and WGS bulk datasets. This folder includes every analysis step and script used.
- **README.md:** A high-level overview of the repository structure and its components.
  

HapMapMix quick start guide
=====================
