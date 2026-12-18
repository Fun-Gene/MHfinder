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

phase_one Chen_for_haplostats_619 Chen-10-MH-panel.txt
phase_one Chen_for_haplostats_79 Chen-10-MH-panel.txt
phase_one Zhu_for_haplostats_619 Zhu-13-MH-panel.txt
phase_one Zhu_for_haplostats_79 Zhu-13-MH-panel.txt

echo "done"
