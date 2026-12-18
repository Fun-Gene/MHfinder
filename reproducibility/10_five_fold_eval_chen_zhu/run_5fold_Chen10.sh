#!/usr/bin/env bash
# Predict each fold test set with the fixed Chen10 MH panel.
# The same mhs-info file is used for every fold.
# MLE writes fixed temp files in the working directory, so each fold uses its own workdir.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SPLIT_ROOT="${SCRIPT_DIR}/../04_split_5fold_plink"
SAMPLE_INFO="${SPLIT_ROOT}/sample_Info.tsv"
PANEL_DIR="${SCRIPT_DIR}/Chen10"
MHS_INFO="${SCRIPT_DIR}/Chen-10-MH-panel.txt"

eval "$(conda shell.bash hook)"
conda activate mhfinder

for N in 1 2 3 4 5; do
    FOLD_DIR="${PANEL_DIR}/fold_${N}"
    WORKDIR="${FOLD_DIR}/workdir"
    TRAIN_PREFIX="${SPLIT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_train"
    TEST_PREFIX="${SPLIT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_test"
    TRAIN_GT="${FOLD_DIR}/train_MH_genotypes.tsv"
    TEST_GT="${FOLD_DIR}/test_MH_genotypes.tsv"
    PRED_PREFIX="${FOLD_DIR}/test"

    mkdir -p "${WORKDIR}"
    echo "start fold_${N}"

    (
        cd "${WORKDIR}"

        MLE_for_MHs_genotypes \
            --plink-prefix "${TRAIN_PREFIX}" \
            --mhs-info-file "${MHS_INFO}" \
            --output "${TRAIN_GT}"

        MLE_for_MHs_genotypes \
            --plink-prefix "${TEST_PREFIX}" \
            --mhs-info-file "${MHS_INFO}" \
            --output "${TEST_GT}"

        Validation_of_MHs_using_test_set \
            --training-genotype-file "${TRAIN_GT}" \
            --test-genotype-file "${TEST_GT}" \
            --sample-info-file "${SAMPLE_INFO}" \
            --output-prefix "${PRED_PREFIX}"
    )

    echo "done fold_${N}"
done

echo "all folds finished. predictions: Chen10/fold_N/test_predictions.tsv"
