#!/usr/bin/env bash
# Organize the selected microhaplotype tables for the eight fold_1 settings.
# The baseline table is already in ../05_five_fold_scgwas/fold_1/ and is not rewritten.
# Settings run one after another.
# plink is capped at 100000 MB.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPT_DIR}/config.sh"
export PLINK_MEMORY_MB="${MEM_SINGLE}"

eval "$(conda shell.bash hook)"
conda activate mhfinder
# conda activate puts the env bin first. Put the memory-capped plink back in front.
export PATH="${SCRIPT_DIR}/bin:${PATH}"

SETTINGS=(maf0.05 maf0.01 r2_1 r2_0.5 r2_0.2 ae_4 ae_2 ae_none)

for NAME in "${SETTINGS[@]}"; do
    SET_DIR="${SCRIPT_DIR}/fold_1/${NAME}"
    MHS_INFO="${SET_DIR}/03_selected_MHs.txt"
    OUTPUT_PREFIX="${SET_DIR}/${NAME}"
    LOG="${SET_DIR}/organize_MHs_info.log"

    if [[ ! -f "${MHS_INFO}" ]]; then
        echo "Microhaplotype file not found: ${MHS_INFO}" >&2
        exit 1
    fi
    if [[ ! -f "${INPUT_PREFIX}.bed" ]]; then
        echo "PLINK file not found: ${INPUT_PREFIX}.bed" >&2
        exit 1
    fi

    echo "start ${NAME}"
    Organize_MHs_information_table \
        -m "${MHS_INFO}" \
        -p "${INPUT_PREFIX}" \
        -o "${OUTPUT_PREFIX}" \
        > "${LOG}" 2>&1
    echo "done ${NAME}"
done

echo "All eight settings finished. Table for each setting: fold_1/<setting>/<setting>_organized_MHs_info.xlsx"
