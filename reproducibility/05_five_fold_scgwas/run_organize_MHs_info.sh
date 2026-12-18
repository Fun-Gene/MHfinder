#!/usr/bin/env bash
# Organize the selected microhaplotype tables for fold_1 through fold_5.
# The five folds run one after another.
# Usage:
#   bash run_organize_MHs_info.sh

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
INPUT_ROOT="${SCRIPT_DIR}/../04_split_5fold_plink"

eval "$(conda shell.bash hook)"
conda activate mhfinder

for N in 1 2 3 4 5; do
    FOLD_DIR="${SCRIPT_DIR}/fold_${N}"
    MHS_INFO="${FOLD_DIR}/03_selected_MHs.txt"
    PLINK_PREFIX="${INPUT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_train"
    OUTPUT_PREFIX="${FOLD_DIR}/fold_${N}"
    LOG="${FOLD_DIR}/organize_MHs_info.log"

    if [[ ! -f "${MHS_INFO}" ]]; then
        echo "Microhaplotype file not found: ${MHS_INFO}" >&2
        exit 1
    fi
    if [[ ! -f "${PLINK_PREFIX}.bed" ]]; then
        echo "PLINK file not found: ${PLINK_PREFIX}.bed" >&2
        exit 1
    fi

    echo "start fold_${N}"
    Organize_MHs_information_table \
        -m "${MHS_INFO}" \
        -p "${PLINK_PREFIX}" \
        -o "${OUTPUT_PREFIX}" \
        > "${LOG}" 2>&1
    echo "done fold_${N}"
done

echo "All five folds finished. Table for each fold: fold_N/fold_N_organized_MHs_info.xlsx"
