#!/usr/bin/env bash
# Merge the five fold index-SNP prediction tables, then evaluate the combined file.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MERGED="${SCRIPT_DIR}/merge_2504_index_SNPs_predictions.tsv"
OUT_PREFIX="${SCRIPT_DIR}/merge_2504_index_SNPs"

eval "$(conda shell.bash hook)"
conda activate mhfinder

{
    head -n 1 "${SCRIPT_DIR}/fold_1/test_predictions.tsv"
    for N in 1 2 3 4 5; do
        tail -n +2 "${SCRIPT_DIR}/fold_${N}/test_predictions.tsv"
    done
} > "${MERGED}"

Evaluation_metrics_ci \
    --predictions "${MERGED}" \
    --output-prefix "${OUT_PREFIX}"
