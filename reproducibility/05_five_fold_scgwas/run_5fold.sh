#!/usr/bin/env bash
# Run the three MHfinder steps on each of the five training folds.
# Parameters match the CONFIG block in ../03_full_cohort_and_benchmark/run_core_benchmark.py.
# Wall time and memory are not recorded. Folds run from fold_1 to fold_5, one after another.
# Usage (from this directory or any other directory):
#   bash run_5fold.sh

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
INPUT_ROOT="${SCRIPT_DIR}/../04_split_5fold_plink"

MAF_THRESHOLD=0.1
FILTER_MODE=union
LENGTH_THRESHOLD=150
MIN_SITE_NUMBER=3
R2_THRESHOLD=0.8
P_THRESHOLD=5e-8
AE_THRESHOLD=3.0

for N in 1 2 3 4 5; do
    FOLD_DIR="${SCRIPT_DIR}/fold_${N}"
    WORKDIR="${FOLD_DIR}/workdir"
    INPUT_PREFIX="${INPUT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_train"
    SAMPLE_INFO="${INPUT_ROOT}/fold_${N}/sample_info_train.tsv"

    STEP1_PREFIX="${FOLD_DIR}/01_filtered_snps"
    STEP1_SNPLIST="${STEP1_PREFIX}.snplist"
    STEP2_MHS="${FOLD_DIR}/02_candidate_MHs.txt"
    STEP3_SELECTED="${FOLD_DIR}/03_selected_MHs.txt"

    LOG1="${FOLD_DIR}/01_snp_filter.log"
    LOG2="${FOLD_DIR}/02_prep_MHs.log"
    LOG3="${FOLD_DIR}/03_scgwas.log"

    if [[ ! -f "${INPUT_PREFIX}.bed" ]]; then
        echo "Input file not found: ${INPUT_PREFIX}.bed" >&2
        exit 1
    fi
    if [[ ! -f "${SAMPLE_INFO}" ]]; then
        echo "Sample info file not found: ${SAMPLE_INFO}" >&2
        exit 1
    fi

    mkdir -p "${WORKDIR}"

    echo "start fold_${N}"

    # Temporary files (kept_fam_*.txt, SCGWAS_*, tmp.snplist, and others) are written
    # in each fold's workdir so the five folds do not overwrite one another.
    (
        cd "${WORKDIR}"

        echo "fold_${N} step 1: snp-filter-based-pop"
        snp-filter-based-pop \
            --input-prefix "${INPUT_PREFIX}" \
            --sample-info "${SAMPLE_INFO}" \
            --maf-threshold "${MAF_THRESHOLD}" \
            --filter-mode "${FILTER_MODE}" \
            --output-prefix "${STEP1_PREFIX}" \
            > "${LOG1}" 2>&1

        echo "fold_${N} step 2: prep-MHs"
        prep-MHs \
            --input-prefix "${INPUT_PREFIX}" \
            --snplist "${STEP1_SNPLIST}" \
            --length-threshold "${LENGTH_THRESHOLD}" \
            --min-site-number "${MIN_SITE_NUMBER}" \
            --r2-threshold "${R2_THRESHOLD}" \
            --output "${STEP2_MHS}" \
            > "${LOG2}" 2>&1

        echo "fold_${N} step 3: screen-MHs-by-SCGWAS"
        screen-MHs-by-SCGWAS \
            --input-prefix "${INPUT_PREFIX}" \
            --sample-info "${SAMPLE_INFO}" \
            --mhs-file "${STEP2_MHS}" \
            --p-threshold "${P_THRESHOLD}" \
            --Ae-threshold "${AE_THRESHOLD}" \
            --output "${STEP3_SELECTED}" \
            > "${LOG3}" 2>&1
    )

    echo "done fold_${N}"
done

echo "All five folds finished. Final result for each fold: fold_N/03_selected_MHs.txt"
