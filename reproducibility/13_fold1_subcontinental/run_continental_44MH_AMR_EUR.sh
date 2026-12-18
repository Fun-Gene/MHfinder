#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

python Extract_AMR_populations.py
python Extract_EUR_populations.py

Validation_of_MHs_using_test_set --training-genotype-file train_MH_genotypes_AMR.tsv --test-genotype-file test_MH_genotypes_AMR.tsv --sample-info-file sample_Info_AMR.tsv --output-prefix test_AMR_predictions
Evaluation_metrics_ci --predictions test_AMR_predictions_predictions.tsv --output-prefix test_AMR

Validation_of_MHs_using_test_set --training-genotype-file train_MH_genotypes_EUR.tsv --test-genotype-file test_MH_genotypes_EUR.tsv --sample-info-file sample_Info_EUR.tsv --output-prefix test_EUR_predictions
Evaluation_metrics_ci --predictions test_EUR_predictions_predictions.tsv --output-prefix test_EUR
