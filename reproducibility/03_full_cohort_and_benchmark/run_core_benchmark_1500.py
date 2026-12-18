#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Core pipeline compute benchmark for MHfinder (Windows / Linux).

Runs the three core CLI commands in order and records for each step:
  - wall_seconds: wall-clock time (includes waiting for PLINK / Rscript)
  - peak_rss_mb: process-tree peak RSS in MiB (parent CLI + recursive children)
  - exit_code

Dependencies:
  pip install psutil
  # and MHfinder editable install so the three CLI entry points are on PATH:
  #   cd MHfinder-main && pip install -e .

External tools required on PATH: plink, Rscript
CLI entry points required on PATH:
  snp-filter-based-pop, prep-MHs, screen-MHs-by-SCGWAS

Usage:
  1. Edit the CONFIG block below (PLINK prefix, sample_info, parameters).
  2. python run_core_benchmark_1500.py
  3. Results: benchmark_runs/<timestamp>_1500/benchmark_results.tsv
     Logs:    benchmark_runs/<timestamp>_1500/logs/<step>.stdout|stderr.txt

Peak RSS is sampled every POLL_INTERVAL_SEC seconds via psutil (process tree).
"""

import os
import sys
import time
import shutil
import datetime
import subprocess

try:
    import psutil
except ImportError:
    print('Error: psutil is required. Install with: pip install psutil', file=sys.stderr)
    sys.exit(1)


# ========================= CONFIG (edit before running) =========================
# Project root = directory containing this script
ROOT = os.path.dirname(os.path.abspath(__file__))

# Input PLINK binary prefix (path without .bed/.bim/.fam) and sample info table
INPUT_PREFIX = os.path.join(ROOT, '../02_preprocess_1kgp3/', 'all_phase3_autosome_snv_clean_plink1_1500')          # <-- change me
SAMPLE_INFO = os.path.join(ROOT, 'sample_info_1500.tsv')              # <-- change me if needed

# Step parameters (aligned with README examples; adjust as needed)
MAF_THRESHOLD = 0.1
FILTER_MODE = 'union'          # all | intersection | union
LENGTH_THRESHOLD = 150         # bp
MIN_SITE_NUMBER = 3
R2_THRESHOLD = 0.8
P_THRESHOLD = 5e-8
AE_THRESHOLD = 3.0
# LOOP_TIMES = None            # unlimited; set an int to cap SCGWAS loops
LOOP_TIMES = None

# Sampling interval for process-tree Peak RSS (seconds)
POLL_INTERVAL_SEC = 0.1
# ================================================================================


run_id = datetime.datetime.now().strftime('%Y%m%d_%H%M%S') + '_1500'
run_dir = os.path.join(ROOT, 'benchmark_runs', run_id)
log_dir = os.path.join(run_dir, 'logs')
os.makedirs(log_dir, exist_ok=True)

# All PLINK / SCGWAS temps go into workdir (chdir before each step)
workdir = os.path.join(run_dir, 'workdir')
os.makedirs(workdir, exist_ok=True)

# Intermediate / final outputs inside this run
step1_out_prefix = os.path.join(run_dir, '01_filtered_snps')
step1_snplist = step1_out_prefix + '.snplist'
step2_mhs = os.path.join(run_dir, '02_candidate_MHs.txt')
step3_selected = os.path.join(run_dir, '03_selected_MHs.txt')
results_tsv = os.path.join(run_dir, 'benchmark_results.tsv')

# Resolve CLI / tools
need_cmds = [
    'plink',
    'Rscript',
    'snp-filter-based-pop',
    'prep-MHs',
    'screen-MHs-by-SCGWAS',
]
missing = [c for c in need_cmds if shutil.which(c) is None]
if missing:
    print('Error: commands not found on PATH: ' + ', '.join(missing), file=sys.stderr)
    print('Install MHfinder (pip install -e MHfinder-main) and ensure plink/Rscript are available.', file=sys.stderr)
    sys.exit(1)

if not os.path.exists(INPUT_PREFIX + '.bed'):
    print(f'Error: PLINK bed not found: {INPUT_PREFIX}.bed', file=sys.stderr)
    print('Edit INPUT_PREFIX in the CONFIG block of this script.', file=sys.stderr)
    sys.exit(1)
if not os.path.exists(SAMPLE_INFO):
    print(f'Error: sample info not found: {SAMPLE_INFO}', file=sys.stderr)
    sys.exit(1)

# Build three steps: (name, argv list without program path — first element is command name)
steps = []
steps.append((
    '01_snp_filter',
    [
        'snp-filter-based-pop',
        '--input-prefix', INPUT_PREFIX,
        '--sample-info', SAMPLE_INFO,
        '--maf-threshold', str(MAF_THRESHOLD),
        '--filter-mode', FILTER_MODE,
        '--output-prefix', step1_out_prefix,
    ],
))
steps.append((
    '02_prep_MHs',
    [
        'prep-MHs',
        '--input-prefix', INPUT_PREFIX,
        '--snplist', step1_snplist,
        '--length-threshold', str(LENGTH_THRESHOLD),
        '--min-site-number', str(MIN_SITE_NUMBER),
        '--r2-threshold', str(R2_THRESHOLD),
        '--output', step2_mhs,
    ],
))
scgwas_cmd = [
    'screen-MHs-by-SCGWAS',
    '--input-prefix', INPUT_PREFIX,
    '--sample-info', SAMPLE_INFO,
    '--mhs-file', step2_mhs,
    '--p-threshold', str(P_THRESHOLD),
    '--Ae-threshold', str(AE_THRESHOLD),
    '--output', step3_selected,
]
if LOOP_TIMES is not None:
    scgwas_cmd.extend(['--loop-times', str(LOOP_TIMES)])
steps.append(('03_scgwas', scgwas_cmd))

# Write results header
out_tsv = open(results_tsv, 'w', encoding='utf-8')
out_tsv.write('step\twall_seconds\tpeak_rss_mb\texit_code\n')
out_tsv.close()

print(f'Benchmark run directory: {run_dir}')
print(f'Workdir (temps): {workdir}')
print(f'Results TSV: {results_tsv}')
print(f'Peak RSS metric: process-tree peak (psutil poll every {POLL_INTERVAL_SEC}s)')

old_cwd = os.getcwd()
os.chdir(workdir)

for step_name, cmd in steps:
    print(f'\n=== {step_name} ===')
    print('Command:', ' '.join(cmd))

    stdout_path = os.path.join(log_dir, step_name + '.stdout.txt')
    stderr_path = os.path.join(log_dir, step_name + '.stderr.txt')
    stdout_f = open(stdout_path, 'w', encoding='utf-8')
    stderr_f = open(stderr_path, 'w', encoding='utf-8')

    t0 = time.perf_counter()
    proc = subprocess.Popen(
        cmd,
        stdout=stdout_f,
        stderr=stderr_f,
        cwd=workdir,
    )
    ps_proc = psutil.Process(proc.pid)
    peak_rss = 0

    while True:
        alive = proc.poll() is None
        tree_rss = 0
        try:
            if ps_proc.is_running():
                tree_rss += ps_proc.memory_info().rss
                for child in ps_proc.children(recursive=True):
                    try:
                        tree_rss += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
        if tree_rss > peak_rss:
            peak_rss = tree_rss
        if not alive:
            break
        time.sleep(POLL_INTERVAL_SEC)

    exit_code = proc.wait()
    wall = time.perf_counter() - t0
    peak_rss_mb = peak_rss / (1024 ** 2)

    stdout_f.close()
    stderr_f.close()

    line = f'{step_name}\t{wall:.6f}\t{peak_rss_mb:.3f}\t{exit_code}\n'
    out_tsv = open(results_tsv, 'a', encoding='utf-8')
    out_tsv.write(line)
    out_tsv.close()

    print(f'wall_seconds={wall:.3f}  peak_rss_mb={peak_rss_mb:.3f}  exit_code={exit_code}')
    if exit_code != 0:
        print(f'Step failed. See logs: {stdout_path} / {stderr_path}', file=sys.stderr)
        os.chdir(old_cwd)
        sys.exit(exit_code)

os.chdir(old_cwd)
print(f'\nBenchmark finished. Results: {results_tsv}')
