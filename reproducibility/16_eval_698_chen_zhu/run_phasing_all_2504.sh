#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

eval "$(conda shell.bash hook)"
conda activate mhfinder

if [ -z "${R_LIBS_USER:-}" ] && [ -d "${HOME}/.R/library" ]; then
  if command -v cygpath >/dev/null 2>&1; then
    export R_LIBS_USER="$(cygpath -m "${HOME}/.R/library")"
  else
    export R_LIBS_USER="${HOME}/.R/library"
  fi
fi

MLE_for_MHs_genotypes --plink-prefix ../02_preprocess_1kgp3/all_phase3_autosome_snv_clean_plink1 --mhs-info-file Chen-10-MH-panel.txt --output Chen_2504_genotypes.txt
MLE_for_MHs_genotypes --plink-prefix ../02_preprocess_1kgp3/all_phase3_autosome_snv_clean_plink1 --mhs-info-file Zhu-13-MH-panel.txt --output Zhu_2504_genotypes.txt
