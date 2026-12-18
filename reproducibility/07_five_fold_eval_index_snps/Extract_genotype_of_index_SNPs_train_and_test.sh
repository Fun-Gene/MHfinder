#!/usr/bin/env bash
# Extract index-SNP genotypes for each fold train and test set.

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SPLIT_ROOT="${SCRIPT_DIR}/../04_split_5fold_plink"

eval "$(conda shell.bash hook)"
conda activate mhfinder

for N in 1 2 3 4 5; do
    FOLD_DIR="${SCRIPT_DIR}/fold_${N}"
    TRAIN_PREFIX="${SPLIT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_train"
    TEST_PREFIX="${SPLIT_ROOT}/fold_${N}/all_phase3_autosome_snv_clean_plink1_test"
    SNPLIST="${FOLD_DIR}/index_SNPs.snplist"

    echo "start fold_${N}"

    plink \
        --bfile "${TRAIN_PREFIX}" \
        --extract "${SNPLIST}" \
        --recodeA \
        --out "${FOLD_DIR}/index_SNPs_genotype_train"

    plink \
        --bfile "${TEST_PREFIX}" \
        --extract "${SNPLIST}" \
        --recodeA \
        --out "${FOLD_DIR}/index_SNPs_genotype_test"

    echo "done fold_${N}"
done
