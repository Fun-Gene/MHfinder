#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_del2MH_2504_genotypes.txt --test-genotype-file MH_for_haplostats_del2MH_619_phased.tsv --sample-info-file sample_Info_2504_619.tsv --output-prefix selected_48MHs_del2MH_619_predictions
Evaluation_metrics_ci --predictions selected_48MHs_del2MH_619_predictions_predictions.tsv --output-prefix selected_48MHs_del2MH_619

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_del2MH_2504_genotypes.txt --test-genotype-file MH_for_haplostats_del2MH_79_phased.tsv --sample-info-file sample_Info_2504_79.tsv --output-prefix selected_48MHs_del2MH_79_predictions
Evaluation_metrics_ci --predictions selected_48MHs_del2MH_79_predictions_predictions.tsv --output-prefix selected_48MHs_del2MH_79

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_del3SNP_2504_genotypes.txt --test-genotype-file MH_for_haplostats_619_phased.tsv --sample-info-file sample_Info_2504_619.tsv --output-prefix selected_48MHs_del3SNP_619_predictions
Evaluation_metrics_ci --predictions selected_48MHs_del3SNP_619_predictions_predictions.tsv --output-prefix selected_48MHs_del3SNP_619

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_del3SNP_2504_genotypes.txt --test-genotype-file MH_for_haplostats_79_phased.tsv --sample-info-file sample_Info_2504_79.tsv --output-prefix selected_48MHs_del3SNP_79_predictions
Evaluation_metrics_ci --predictions selected_48MHs_del3SNP_79_predictions_predictions.tsv --output-prefix selected_48MHs_del3SNP_79

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_impute3SNP_2504_genotypes.txt --test-genotype-file MH_for_haplostats_impute3SNP_619_phased.tsv --sample-info-file sample_Info_2504_619.tsv --output-prefix selected_48MHs_impute3SNP_619_predictions
Evaluation_metrics_ci --predictions selected_48MHs_impute3SNP_619_predictions_predictions.tsv --output-prefix selected_48MHs_impute3SNP_619

Validation_of_MHs_using_test_set --training-genotype-file selected_48MHs_impute3SNP_2504_genotypes.txt --test-genotype-file MH_for_haplostats_impute3SNP_79_phased.tsv --sample-info-file sample_Info_2504_79.tsv --output-prefix selected_48MHs_impute3SNP_79_predictions
Evaluation_metrics_ci --predictions selected_48MHs_impute3SNP_79_predictions_predictions.tsv --output-prefix selected_48MHs_impute3SNP_79
