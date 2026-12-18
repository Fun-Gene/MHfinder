#!/usr/bin/env bash
# Shared paths and parameters. Values match the original 5-fold screen;
# each run changes only the parameter under test.

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# Activate the mhfinder environment before running, or prepend an optional local bin/ wrapper if present.
if [[ -d "${SCRIPT_DIR}/bin" ]]; then
    export PATH="${SCRIPT_DIR}/bin:${PATH}"
fi

RUN_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
INPUT_PREFIX="${RUN_ROOT}/04_split_5fold_plink/fold_1/all_phase3_autosome_snv_clean_plink1_train"
SAMPLE_INFO="${RUN_ROOT}/04_split_5fold_plink/fold_1/sample_info_train.tsv"
BASE_DIR="${RUN_ROOT}/05_five_fold_scgwas/fold_1"
BASE_MH="${BASE_DIR}/02_candidate_MHs.txt"
BASE_LD="${BASE_DIR}/all_phase3_autosome_snv_clean_plink1_train_len150_n3_r0.8.ld"

OUT_ROOT="${SCRIPT_DIR}/fold_1"

# Unchanged parameters keep the recommended values.
FILTER_MODE=union
LENGTH_THRESHOLD=150
MIN_SITE_NUMBER=3
R2_BASE=0.8
P_THRESHOLD=5e-8
AE_BASE=3.0

# Optional PLINK memory limits (MB) and parallel job cap; adjust for local hardware.
MEM_SINGLE=100000
MEM_PARALLEL=40000
MAX_JOBS=4

PYTHON="${PYTHON:-python}"
