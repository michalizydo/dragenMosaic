

mkdir /COLO/DS_$1_out
mkdir /COLO/DS_$1_out/tmp
export TMPDIR=/COLO/DS_$1_out/tmp
singularity run \

--bind /COLO/:/COLO \
--bind /COLO/DS_$1_out/:/COLO/DS_$1_out \
deepsomatic_1.9.0.sif \
run_deepsomatic \
--model_type=WGS_TUMOR_ONLY \
--ref=/COLO/grch38_genome_mainchrs_bwa.fa \
--reads_tumor=/COLO/$1 \
--output_vcf=/DS_$1_out/$(basename -s .bam $1)_deepsomatic_output.vcf.gz \
--sample_name_tumor=$(basename -s .bam $1) \
--num_shards=24 \
--logging_dir=/COLO/DS_$1_out/logs \
--intermediate_results_dir=/COLO/DS_$1_out/intermediate_results_dir \
--use_default_pon_filtering=true

