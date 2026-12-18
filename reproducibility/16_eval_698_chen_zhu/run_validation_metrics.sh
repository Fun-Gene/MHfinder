#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

Validation_of_MHs_using_test_set --training-genotype-file Chen_2504_genotypes.txt --test-genotype-file Chen_for_haplostats_619_phased.tsv --sample-info-file sample_Info_2504_619.tsv --output-prefix Chen_619_predictions
Evaluation_metrics_ci --predictions Chen_619_predictions_predictions.tsv --output-prefix Chen_619

Validation_of_MHs_using_test_set --training-genotype-file Chen_2504_genotypes.txt --test-genotype-file Chen_for_haplostats_79_phased.tsv --sample-info-file sample_Info_2504_79.tsv --output-prefix Chen_79_predictions
Evaluation_metrics_ci --predictions Chen_79_predictions_predictions.tsv --output-prefix Chen_79

Validation_of_MHs_using_test_set --training-genotype-file Zhu_2504_genotypes.txt --test-genotype-file Zhu_for_haplostats_619_phased.tsv --sample-info-file sample_Info_2504_619.tsv --output-prefix Zhu_619_predictions
Evaluation_metrics_ci --predictions Zhu_619_predictions_predictions.tsv --output-prefix Zhu_619

Validation_of_MHs_using_test_set --training-genotype-file Zhu_2504_genotypes.txt --test-genotype-file Zhu_for_haplostats_79_phased.tsv --sample-info-file sample_Info_2504_79.tsv --output-prefix Zhu_79_predictions
Evaluation_metrics_ci --predictions Zhu_79_predictions_predictions.tsv --output-prefix Zhu_79
