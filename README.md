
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
============================
This repository provides a mosaic variant benchmark dataset generated from a HapMap mixture of three GIAB samples: ```HG001```, ```HG002```, and ```HG003```. The ```HapMap_Mix_Benchmark``` folder contains:
- A shell script that downloads the GIAB genome-wide small variant benchmark sets for each sample
- The corresponding high-confidence benchmark regions
- Instructions on how these are combined to create the HapMap mix–based mosaic benchmark

Use this quickstart to get up and running.

1. **Clone the repository**
   ```bash
   git clone https://github.com/michalizydo/dragenMosaic.git
   cd dragenMosaic/HapMap_Mix_Benchmark
   ```
2. **Review the README**

   - The detailed description of the benchmark generation is in the README:
   ```bash
   HapMap_Mix_Benchmark/README.md
   ```
   - Direct link:
   ```bash     
   https://github.com/michalizydo/dragenMosaic/blob/main/HapMap_Mix_Benchmark/README.md
   ```
   - Read this file first to understand:
     - The HapMap mix design
     - Which GIAB truth sets and regions are used?
     - How the benchmark files are structured and where outputs are written?

3. **Make the benchmark script executable**

   - The script ```script_benchmark.sh``` contains all commands and downloadable links to the GIAB benchmark sets and high-confidence regions.
   ```bash
   chmod +x script_benchmark.sh
   ```
   - You can inspect it to see exactly which files are downloaded and how they are combined:
   ```bash
   less script_benchmark.sh
   ```
   - Script link for reference:
   ```bash
   https://github.com/michalizydo/dragenMosaic/blob/main/HapMap_Mix_Benchmark/script_benchmark.sh
   ```

4. **Run the benchmark generation script**
   From inside HapMap_Mix_Benchmark, run:
   ```bash
   ./script_benchmark.sh
   ```
   This will:
     - Download the individual GIAB small variant benchmark ```VCF```s for ```HG001```, ```HG002```, ```HG003```
     - Download their high-confidence benchmark region ```BED``` files
     - Prepare the files needed to construct the HapMap mixture–based mosaic benchmark dataset
     - Depending on your environment, you may need basic Unix tools (e.g. ```bash```, ```wget/curl```) and standard genomics utilities (e.g. ```bcftools```, ```bedtools```) if they are used inside the script.

5. **Use the resulting benchmark dataset**

   Once the script completes, you will have a set of benchmark files suitable for:
   - Mosaic / somatic variant calling evaluation
   - Comparing DRAGEN mosaic calls (or any other mosaic caller) against a curated benchmark
   - Calculating metrics such as ```sensitivity```, ```precision```, and ```F-measure``` within the high-confidence regions of the GIAB samples

   Refer back to the README.md for:
   - Exact paths and file names of the generated benchmark ```VCF```s/```BED```s
   - Any recommended commands or example pipelines for evaluating mosaic calls against this benchmark

6. **Reproducibility and customization**

   If you want to:
   - Change download locations
   - Use a different output directory
   - Integrate the benchmark into your own pipeline
   - you can edit ```script_benchmark.sh``` accordingly and re-run it. Keeping the script under version control ensures your benchmark generation steps are fully reproducible.
