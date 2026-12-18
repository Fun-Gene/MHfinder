# -*- coding: utf-8 -*-
# Sample nested stratified subsets of 500/1000/1500/2000 individuals preserving superpopulation proportions (seed=1).
# Writes sample_info_N.tsv in this directory and extracts the corresponding all-autosome PLINK 1 subsets.

import os
import random
import subprocess
import sys

base_dir = os.path.dirname(os.path.abspath(__file__))
info_path = os.path.normpath(os.path.join(base_dir, "..", "01_assign_5fold", "sample_Info.tsv"))
in_prefix = os.path.normpath(os.path.join(
    base_dir, "..", "02_preprocess_1kgp3",
    "all_phase3_autosome_snv_clean_plink1"))
sizes = [500, 1000, 1500, 2000]
random.seed(1)

for ext in [".bed", ".bim", ".fam"]:
    if not os.path.exists(in_prefix + ext):
        sys.exit("missing input: " + in_prefix + ext)

rows = []
by_pop = {}
infile = open(info_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    line = line.rstrip("\r\n")
    if line == "":
        continue
    fid, iid, pop = line.split("\t")
    row = (fid, iid, pop)
    rows.append(row)
    if pop not in by_pop:
        by_pop[pop] = []
    by_pop[pop].append(row)
infile.close()

total = len(rows)
pop_names = sorted(by_pop.keys())
for pop in pop_names:
    random.shuffle(by_pop[pop])

for n in sizes:
    quota = []
    used = 0
    for pop in pop_names:
        exact = n * len(by_pop[pop]) / total
        base = int(exact)
        quota.append([pop, base, exact - base])
        used += base
    quota.sort(key=lambda item: item[2], reverse=True)
    for i in range(n - used):
        quota[i][1] += 1

    chosen = {}
    for pop, k, frac in quota:
        if k > len(by_pop[pop]):
            sys.exit(pop + " only has " + str(len(by_pop[pop])) + " people")
        for row in by_pop[pop][:k]:
            chosen[row[1]] = row
        print(str(n) + "\t" + pop + "\t" + str(k), flush=True)

    out_info = os.path.join(base_dir, "sample_info_" + str(n) + ".tsv")
    keep_path = os.path.join(base_dir, "_keep_" + str(n) + ".txt")
    outfile = open(out_info, "w", encoding="utf-8", newline="\n")
    keepfile = open(keep_path, "w", encoding="utf-8", newline="\n")
    outfile.write("FID\tIID\tpopulation\n")
    kept = 0
    for row in rows:
        if row[1] in chosen:
            outfile.write(row[0] + "\t" + row[1] + "\t" + row[2] + "\n")
            keepfile.write(row[0] + " " + row[1] + "\n")
            kept += 1
    outfile.close()
    keepfile.close()
    if kept != n:
        sys.exit("wrote " + str(kept) + " rows for N=" + str(n))

    out_prefix = in_prefix + "_" + str(n)
    for ext in [".bed", ".bim", ".fam", ".log", ".nosex"]:
        old_path = out_prefix + ext
        if os.path.exists(old_path):
            os.remove(old_path)
    print("plink " + str(n), flush=True)
    subprocess.run([
        "plink",
        "--bfile", in_prefix,
        "--keep", keep_path,
        "--make-bed",
        "--out", out_prefix,
    ], check=True)
    os.remove(keep_path)
    print("wrote " + out_prefix, flush=True)

print("done", flush=True)
