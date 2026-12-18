#!/usr/bin/env bash
# Merge the five fold prediction tables for the fixed Chen10 panel, then evaluate the combined file.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PANEL_DIR="${SCRIPT_DIR}/Chen10"
MERGED="${PANEL_DIR}/merge_2504_predictions.tsv"
OUT_PREFIX="${PANEL_DIR}/merge_2504"

eval "$(conda shell.bash hook)"
conda activate mhfinder

{
    head -n 1 "${PANEL_DIR}/fold_1/test_predictions.tsv"
    for N in 1 2 3 4 5; do
        tail -n +2 "${PANEL_DIR}/fold_${N}/test_predictions.tsv"
    done
} > "${MERGED}"

Evaluation_metrics_ci \
    --predictions "${MERGED}" \
    --output-prefix "${OUT_PREFIX}"
