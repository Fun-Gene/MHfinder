#!/usr/bin/env bash
# Evaluate each fold prediction table separately for the fixed Chen10 panel.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PANEL_DIR="${SCRIPT_DIR}/Chen10"

eval "$(conda shell.bash hook)"
conda activate mhfinder

for N in 1 2 3 4 5; do
    FOLD_DIR="${PANEL_DIR}/fold_${N}"
    echo "start fold_${N}"

    Evaluation_metrics_ci \
        --predictions "${FOLD_DIR}/test_predictions.tsv" \
        --output-prefix "${PANEL_DIR}/fold_${N}"

    echo "done fold_${N}"
done
