#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

TRAIN_GT="../06_five_fold_eval_scgwas/fold_1/train_MH_genotypes.tsv"
TEST_GT="../06_five_fold_eval_scgwas/fold_1/test_MH_genotypes.tsv"
SAMPLE_INFO="../04_split_5fold_plink/sample_Info.tsv"

for SEED in 1234 567 890; do
    python Naive_Bayes_random_kept_MHs_testset.py \
        --mhs-genotype-file-train "${TRAIN_GT}" \
        --mhs-genotype-file-test "${TEST_GT}" \
        --sample-info-file "${SAMPLE_INFO}" \
        --random-seed "${SEED}" \
        --times 10000 \
        --output-dir "random_kept_test_seed_${SEED}"
done