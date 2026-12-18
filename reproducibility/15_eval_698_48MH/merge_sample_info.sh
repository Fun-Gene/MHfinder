#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

base="../04_split_5fold_plink/sample_Info.tsv"

merge_one() {
  extra="$1"
  out="$2"
  {
    cat "$base"
    tail -n +2 "$extra"
  } > "$out"
  echo "wrote ${out}"
}

merge_one sample_Info_79.tsv sample_Info_2504_79.tsv
merge_one sample_Info_619.tsv sample_Info_2504_619.tsv
