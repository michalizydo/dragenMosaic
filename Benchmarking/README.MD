Benchmarking DRAGEN and other mosaic callers.

This repository contains code and workflows for benchmarking mosaic variant callers on deep whole-genome sequencing data, 
comparing DRAGEN (including 500× high-sensitivity mode) against tools such as MosaicForecast, DeepMosaic, and DeepSomatic
across multiple truth sets and sample types. We quantify sensitivity, precision, and F1 across variant allele frequency 
bins down to ultra-low VAF, and characterize caller-specific error profiles and trade-offs.

Each of the subdirectories contain instructions and commands/scripts used to perform variant calling, mosaic variant annotation
and identification and benchmarking, to produce results discussed in this work.
