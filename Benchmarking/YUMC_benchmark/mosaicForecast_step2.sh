#!/bin/bash
module load R
Rscript Prediction.R $1 MosaicForecast/models_trained/250xRFmodel_addRMSK_Refine.rds Refine $1_predictions.txt 


