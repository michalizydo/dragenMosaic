singularity exec --cleanenv -B hg002:/data -B 2020-06-07:/annovar deepmosaic.sif deepmosaic-draw -i /data/$1 -o /data/$1_deepmosaic_draw -a /annovar -b hg38 -db gnomad41_genome
