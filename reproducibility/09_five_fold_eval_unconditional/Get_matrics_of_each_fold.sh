#!/usr/bin/env bash
# Evaluate each fold prediction table separately.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

eval "$(conda shell.bash hook)"
conda activate mhfinder

for N in 1 2 3 4 5; do
    FOLD_DIR="${SCRIPT_DIR}/fold_${N}"
    echo "start fold_${N}"

    Evaluation_metrics_ci \
        --predictions "${FOLD_DIR}/test_predictions.tsv" \
        --output-prefix "${SCRIPT_DIR}/fold_${N}_unconditional"

    echo "done fold_${N}"
done
