#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

EVAL_DIR="../15_eval_698_48MH"

mkdir -p test_619 test_79
cp "${EVAL_DIR}/MH_for_haplostats_del2MH_619_phased.tsv" test_619/
cp "${EVAL_DIR}/selected_48MHs_del2MH_619_predictions_predictions.tsv" test_619/test_predictions.tsv
cp "${EVAL_DIR}/MH_for_haplostats_del2MH_79_phased.tsv" test_79/
cp "${EVAL_DIR}/selected_48MHs_del2MH_79_predictions_predictions.tsv" test_79/test_predictions.tsv

python Naive_Bayes_random_kept_MHs_testset.py \
    --mhs-genotype-file-train "${EVAL_DIR}/selected_48MHs_del2MH_2504_genotypes.txt" \
    --mhs-genotype-file-test test_619/MH_for_haplostats_del2MH_619_phased.tsv \
    --sample-info-file "${EVAL_DIR}/sample_Info_2504_619.tsv" \
    --random-seed 1234 --times 10000 \
    --output-dir random_kept_619_seed_1234

python Naive_Bayes_random_kept_MHs_testset.py \
    --mhs-genotype-file-train "${EVAL_DIR}/selected_48MHs_del2MH_2504_genotypes.txt" \
    --mhs-genotype-file-test test_79/MH_for_haplostats_del2MH_79_phased.tsv \
    --sample-info-file "${EVAL_DIR}/sample_Info_2504_79.tsv" \
    --random-seed 1234 --times 10000 \
    --output-dir random_kept_79_seed_1234

python Summarize_random_kept_metrics.py \
    --accuracy-file "${EVAL_DIR}/selected_48MHs_del2MH_619_accuracy.txt" \
    --metrics-xlsx "${EVAL_DIR}/selected_48MHs_del2MH_619_metrics_with_CI.xlsx" \
    --kept-dir random_kept_619_seed_1234 \
    --output supplementary_table_4_619_seed_1234.xlsx

python Summarize_random_kept_metrics.py \
    --accuracy-file "${EVAL_DIR}/selected_48MHs_del2MH_79_accuracy.txt" \
    --metrics-xlsx "${EVAL_DIR}/selected_48MHs_del2MH_79_metrics_with_CI.xlsx" \
    --kept-dir random_kept_79_seed_1234 \
    --output supplementary_table_4_79_seed_1234.xlsx

python Quantile_of_Chen_Zhu_in_random_kept.py \
    --chen-zhu-dir ../16_eval_698_chen_zhu \
    --random-dir-79 random_kept_79_seed_1234 \
    --random-dir-619 random_kept_619_seed_1234
