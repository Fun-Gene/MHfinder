# -*- coding: utf-8 -*-
# Keep EUR samples with their specific population, then subset train and test genotypes.

import os

base_dir = os.path.dirname(os.path.abspath(__file__))
panel_path = os.path.normpath(os.path.join(
    base_dir, "..", "01_assign_5fold",
    "integrated_call_samples_v3.20130502.ALL.panel"))
train_path = os.path.normpath(os.path.join(
    base_dir, "..", "06_five_fold_eval_scgwas", "fold_1", "train_MH_genotypes.tsv"))
test_path = os.path.normpath(os.path.join(
    base_dir, "..", "06_five_fold_eval_scgwas", "fold_1", "test_MH_genotypes.tsv"))
info_out = os.path.join(base_dir, "sample_Info_EUR.tsv")
train_out = os.path.join(base_dir, "train_MH_genotypes_EUR.tsv")
test_out = os.path.join(base_dir, "test_MH_genotypes_EUR.tsv")

eur_pop = {}
infile = open(panel_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    parts = line.rstrip("\r\n").split("\t")
    if parts[2] == "EUR":
        eur_pop[parts[0]] = parts[1]
infile.close()

outfile = open(info_out, "w", encoding="utf-8", newline="\n")
outfile.write("FID\tIID\tpopulation\n")
for sample in eur_pop:
    outfile.write("0\t" + sample + "\t" + eur_pop[sample] + "\n")
outfile.close()
print(str(len(eur_pop)) + " EUR samples -> " + info_out)

for src, dst in [(train_path, train_out), (test_path, test_out)]:
    infile = open(src, "r", encoding="utf-8")
    outfile = open(dst, "w", encoding="utf-8", newline="\n")
    outfile.write(infile.readline().rstrip("\r\n") + "\n")
    kept = 0
    for line in infile:
        raw = line.rstrip("\r\n")
        if raw.split("\t")[1] in eur_pop:
            outfile.write(raw + "\n")
            kept += 1
    infile.close()
    outfile.close()
    print(str(kept) + " rows -> " + dst)
