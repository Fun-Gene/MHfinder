#!/usr/bin/env bash
# Front steps only. Screening is left to run_screen.sh.
# 1. Rebuild r2=0.8 from the existing fold_1 .ld file. It must match the original candidates.
# 2. Build r2=0.2, 0.5, and 1 (1 means no r2 limit). This step does not call plink.
# 3. Rerun MAF 0.01 and 0.05 from SNP filtering. LD runs one job at a time.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

if [[ ! -f "${BASE_LD}" ]]; then
    echo "Original ld file not found: ${BASE_LD}" >&2
    exit 1
fi
if [[ ! -f "${BASE_MH}" ]]; then
    echo "Original candidate file not found: ${BASE_MH}" >&2
    exit 1
fi
if [[ ! -f "${INPUT_PREFIX}.bed" ]]; then
    echo "Genotype file not found: ${INPUT_PREFIX}.bed" >&2
    exit 1
fi

mkdir -p "${OUT_ROOT}"

echo "Checking r2=0.8 against the original candidate list"
check_dir="${OUT_ROOT}/check_r0.8"
mkdir -p "${check_dir}"
"${PYTHON}" "${SCRIPT_DIR}/prep_MHs_from_ld.py" \
    --ld-file "${BASE_LD}" \
    --length-threshold "${LENGTH_THRESHOLD}" \
    --min-site-number "${MIN_SITE_NUMBER}" \
    --r2-threshold "${R2_BASE}" \
    --output "${check_dir}/02_candidate_MHs.txt" \
    > "${check_dir}/02_prep_MHs.log" 2>&1
if ! diff -q "${check_dir}/02_candidate_MHs.txt" "${BASE_MH}" > /dev/null; then
    echo "Check failed: r2=0.8 output does not match the original 02_candidate_MHs.txt. Stopped." >&2
    echo "See ${check_dir}/02_prep_MHs.log" >&2
    exit 1
fi
echo "Check passed"

for r2 in 0.2 0.5 1; do
    dir="${OUT_ROOT}/r2_${r2}"
    mkdir -p "${dir}"
    echo "Building r2=${r2} (other settings unchanged: MAF 0.1, length 150, minimum 3 sites)"
    "${PYTHON}" "${SCRIPT_DIR}/prep_MHs_from_ld.py" \
        --ld-file "${BASE_LD}" \
        --length-threshold "${LENGTH_THRESHOLD}" \
        --min-site-number "${MIN_SITE_NUMBER}" \
        --r2-threshold "${r2}" \
        --output "${dir}/02_candidate_MHs.txt" \
        > "${dir}/02_prep_MHs.log" 2>&1
    echo "Finished r2=${r2}. Candidates: ${dir}/02_candidate_MHs.txt"
done

export PLINK_MEMORY_MB="${MEM_SINGLE}"

for maf in 0.01 0.05; do
    dir="${OUT_ROOT}/maf${maf}"
    work="${dir}/workdir"
    log2="${dir}/02_prep_MHs.log"
    if [[ -f "${log2}" ]] && grep -q "Microhaplotype preparation completed" "${log2}"; then
        echo "MAF=${maf} candidates already exist. Skipping. Delete ${dir} to rerun."
        continue
    fi
    mkdir -p "${work}"
    echo "Starting MAF=${maf}: filter, then LD and candidate building (plink memory ${MEM_SINGLE} MB)"
    (
        cd "${work}"
        snp-filter-based-pop \
            --input-prefix "${INPUT_PREFIX}" \
            --sample-info "${SAMPLE_INFO}" \
            --maf-threshold "${maf}" \
            --filter-mode "${FILTER_MODE}" \
            --output-prefix "${dir}/01_filtered_snps" \
            > "${dir}/01_snp_filter.log" 2>&1
        prep-MHs \
            --input-prefix "${INPUT_PREFIX}" \
            --snplist "${dir}/01_filtered_snps.snplist" \
            --length-threshold "${LENGTH_THRESHOLD}" \
            --min-site-number "${MIN_SITE_NUMBER}" \
            --r2-threshold "${R2_BASE}" \
            --output "${dir}/02_candidate_MHs.txt" \
            > "${dir}/02_prep_MHs.log" 2>&1
    )
    echo "Finished MAF=${maf}. Candidates: ${dir}/02_candidate_MHs.txt"
done

echo "Front steps finished. Next: bash run_screen.sh"
