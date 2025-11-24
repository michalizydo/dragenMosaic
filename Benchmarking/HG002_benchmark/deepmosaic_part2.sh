#!/bin/bash

export TMPDIR=/tmp
export SINGULARITYENV_TMPDIR=/tmp
singularity exec --cleanenv -B hg002/:/data  deepmosaic_latest.sif deepmosaic-predict -i /data/$1/features.txt -o /data/$1_deepmosaic_predict.txt -m efficientnet-b4_epoch_6.pt -b 30 -gb hg38


