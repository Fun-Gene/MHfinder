#!/usr/bin/env bash
# Evaluate each fold_1 parameter setting separately.
# Same command as ../08_five_fold_eval_maxIn/Get_matrics_of_each_fold.sh.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

eval "$(conda shell.bash hook)"
conda activate mhfinder

SETTINGS=(ae_none ae_2 ae_4 r2_0.2 r2_0.5 r2_1 maf0.01 maf0.05)

for NAME in "${SETTINGS[@]}"; do
    SET_DIR="${SCRIPT_DIR}/fold_1/${NAME}"
    PREDICTIONS="${SET_DIR}/test_predictions.tsv"

    if [[ ! -f "${PREDICTIONS}" ]]; then
        echo "Prediction file not found: ${PREDICTIONS}" >&2
        exit 1
    fi

    echo "start ${NAME}"

    Evaluation_metrics_ci \
        --predictions "${PREDICTIONS}" \
        --output-prefix "${SET_DIR}/test_leakage_free"

    echo "done ${NAME}"
done

echo "all settings finished. metrics: fold_1/<setting>/test_leakage_free_metrics_with_CI.xlsx"
