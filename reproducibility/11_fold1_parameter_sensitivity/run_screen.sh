#!/usr/bin/env bash
# Parallel stepwise screens. At most 4 jobs at once, 40000 MB plink memory each.
# A free slot is filled as soon as any running job finishes.
# Each job has its own workdir so temporary files do not overwrite each other.
# Nothing is written back to the original fold_1.
# A finished job is skipped. A job that is already running is left alone.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

# name|candidate file|Ae. "none" omits the Ae threshold. r2 and MAF jobs keep the original Ae 3.0.
jobs=(
    "ae_none|${BASE_MH}|none"
    "ae_2|${BASE_MH}|2"
    "ae_4|${BASE_MH}|4"
    "r2_0.2|${OUT_ROOT}/r2_0.2/02_candidate_MHs.txt|${AE_BASE}"
    "r2_0.5|${OUT_ROOT}/r2_0.5/02_candidate_MHs.txt|${AE_BASE}"
    "r2_1|${OUT_ROOT}/r2_1/02_candidate_MHs.txt|${AE_BASE}"
    "maf0.01|${OUT_ROOT}/maf0.01/02_candidate_MHs.txt|${AE_BASE}"
    "maf0.05|${OUT_ROOT}/maf0.05/02_candidate_MHs.txt|${AE_BASE}"
)

missing=0
for job in "${jobs[@]}"; do
    IFS='|' read -r name mhs ae <<< "${job}"
    if [[ ! -f "${mhs}" ]]; then
        echo "Candidate file not found: ${mhs}" >&2
        missing=1
    fi
done
if (( missing )); then
    echo "Run bash run_front.sh first." >&2
    exit 1
fi

# Start one screen in this shell. Do not call this inside $(); the parent could not wait on that job.
start_one() {
    local name=$1
    local mhs=$2
    local ae=$3
    local dir="${OUT_ROOT}/${name}"
    local work="${dir}/workdir"
    local log="${dir}/03_scgwas.log"
    rm -rf "${work}"
    mkdir -p "${work}"
    (
        set -euo pipefail
        cd "${work}"
        export PLINK_MEMORY_MB="${MEM_PARALLEL}"
        cmd=(
            screen-MHs-by-SCGWAS
            --input-prefix "${INPUT_PREFIX}"
            --sample-info "${SAMPLE_INFO}"
            --mhs-file "${mhs}"
            --p-threshold "${P_THRESHOLD}"
            --output "${dir}/03_selected_MHs.txt"
        )
        if [[ "${ae}" != "none" ]]; then
            cmd+=(--Ae-threshold "${ae}")
        fi
        "${cmd[@]}" > "${log}" 2>&1
    ) &
}

# How many screen-MHs processes are alive, including jobs started by an earlier run.
screen_count() {
    local n
    n=$(pgrep -cf 'screen-MHs-by-SCGWAS' || true)
    echo "${n:-0}"
}

pids=()
fail=0

# Drop finished child processes from pids. A failed child sets fail=1.
reap_finished() {
    local still=() pid
    if (( ${#pids[@]} == 0 )); then
        return
    fi
    for pid in "${pids[@]}"; do
        if kill -0 "${pid}" 2>/dev/null; then
            still+=("${pid}")
        elif ! wait "${pid}"; then
            fail=1
        fi
    done
    pids=()
    if (( ${#still[@]} > 0 )); then
        pids=("${still[@]}")
    fi
}

for job in "${jobs[@]}"; do
    IFS='|' read -r name mhs ae <<< "${job}"
    dir="${OUT_ROOT}/${name}"
    log="${dir}/03_scgwas.log"
    if [[ -f "${log}" ]] && grep -q "Stepwise conditional GWAS screening completed" "${log}"; then
        echo "${name} already finished. Skipping."
        continue
    fi
    if pgrep -af 'screen-MHs-by-SCGWAS' | grep -F -- "${dir}/03_selected_MHs.txt" >/dev/null; then
        echo "${name} is already running. Leaving it alone."
        continue
    fi
    while (( $(screen_count) >= MAX_JOBS )); do
        if (( fail )); then
            echo "A screen failed. See 03_scgwas.log in the matching fold_1 directory." >&2
            exit 1
        fi
        sleep 30
        reap_finished
    done
    if (( fail )); then
        echo "A screen failed. See 03_scgwas.log in the matching fold_1 directory." >&2
        exit 1
    fi
    echo "Starting ${name} (Ae=${ae}, plink memory ${MEM_PARALLEL} MB)"
    start_one "${name}" "${mhs}" "${ae}"
    pids+=("$!")
    # Give the new process time to appear in the process list before counting slots again.
    sleep 2
done

# Wait until every group has the completion line, including screens left running by an earlier launch.
while true; do
    reap_finished
    if (( fail )); then
        echo "A screen failed. See 03_scgwas.log in the matching fold_1 directory." >&2
        exit 1
    fi
    pending=0
    for job in "${jobs[@]}"; do
        IFS='|' read -r name mhs ae <<< "${job}"
        log="${OUT_ROOT}/${name}/03_scgwas.log"
        if [[ -f "${log}" ]] && grep -q "Stepwise conditional GWAS screening completed" "${log}"; then
            continue
        fi
        if pgrep -af 'screen-MHs-by-SCGWAS' | grep -F -- "${OUT_ROOT}/${name}/03_selected_MHs.txt" >/dev/null; then
            pending=1
            continue
        fi
        echo "${name} stopped before finishing. See ${log}" >&2
        exit 1
    done
    if (( pending == 0 )); then
        break
    fi
    sleep 30
done

echo "All screens finished. Each result is fold_1/<name>/03_selected_MHs.txt"
