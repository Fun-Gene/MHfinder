#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

Evaluation_metrics_ci -p min_ACC_13_and_10/kept_13_min_ACC_predictions.tsv -o min_ACC_13_and_10/kept_13_min_ACC
Evaluation_metrics_ci -p min_ACC_13_and_10/kept_10_min_ACC_predictions.tsv -o min_ACC_13_and_10/kept_10_min_ACC