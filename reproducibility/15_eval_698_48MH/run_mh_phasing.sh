#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

if [ -z "${R_LIBS_USER:-}" ] && [ -d "${HOME}/.R/library" ]; then
  if command -v cygpath >/dev/null 2>&1; then
    export R_LIBS_USER="$(cygpath -m "${HOME}/.R/library")"
  else
    export R_LIBS_USER="${HOME}/.R/library"
  fi
fi

if command -v Rscript >/dev/null 2>&1; then
  RSCRIPT=Rscript
else
  RSCRIPT="${RSCRIPT:-Rscript}"
fi

phase_one() {
  prefix="$1"
  mhs="$2"
  out="${prefix}_phased.tsv"
  echo "phasing ${prefix}"
  "$RSCRIPT" MHs_phasing.R -p "$prefix" -m "$mhs" -o "$out"
}

phase_one MH_for_haplostats_619 03_selected_MHs_renamed_del3SNP.txt
phase_one MH_for_haplostats_79 03_selected_MHs_renamed_del3SNP.txt
phase_one MH_for_haplostats_del2MH_619 03_selected_MHs_renamed_del2MH.txt
phase_one MH_for_haplostats_del2MH_79 03_selected_MHs_renamed_del2MH.txt
phase_one MH_for_haplostats_impute3SNP_619 03_selected_MHs_renamed_impute3SNP.txt
phase_one MH_for_haplostats_impute3SNP_79 03_selected_MHs_renamed_impute3SNP.txt

echo "done"
