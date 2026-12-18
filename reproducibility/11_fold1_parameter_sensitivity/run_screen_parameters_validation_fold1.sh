#!/usr/bin/env bash
# Predict the fold_1 test set for each screened parameter setting.
# Same three commands as ../08_five_fold_eval_maxIn/run_5fold.sh.
# Settings run one after another.
# MLE writes fixed temp files in the working directory, so each setting uses its own workdir.
# plink is capped at 100000 MB. One setting runs at a time, under the 200 GB quota.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SPLIT_ROOT="${SCRIPT_DIR}/../04_split_5fold_plink"
SAMPLE_INFO="${SPLIT_ROOT}/sample_Info.tsv"
TRAIN_PREFIX="${SPLIT_ROOT}/fold_1/all_phase3_autosome_snv_clean_plink1_train"
TEST_PREFIX="${SPLIT_ROOT}/fold_1/all_phase3_autosome_snv_clean_plink1_test"

export PATH="${SCRIPT_DIR}/bin:${PATH}"
export PLINK_MEMORY_MB=100000

eval "$(conda shell.bash hook)"
conda activate mhfinder
# conda activate puts the env bin first. Put the memory-capped plink back in front.
export PATH="${SCRIPT_DIR}/bin:${PATH}"

SETTINGS=(ae_none ae_2 ae_4 r2_0.2 r2_0.5 r2_1 maf0.01 maf0.05)

for NAME in "${SETTINGS[@]}"; do
    SET_DIR="${SCRIPT_DIR}/fold_1/${NAME}"
    WORKDIR="${SET_DIR}/workdir_validation"
    MHS_INFO="${SET_DIR}/03_selected_MHs.txt"
    TRAIN_GT="${SET_DIR}/train_MH_genotypes.tsv"
    TEST_GT="${SET_DIR}/test_MH_genotypes.tsv"
    PRED_PREFIX="${SET_DIR}/test"

    if [[ ! -f "${MHS_INFO}" ]]; then
        echo "Selected MH file not found: ${MHS_INFO}" >&2
        exit 1
    fi

    mkdir -p "${WORKDIR}"
    echo "start ${NAME}"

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

    echo "done ${NAME}"
done

echo "all settings finished. predictions: fold_1/<setting>/test_predictions.tsv"
