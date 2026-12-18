# -*- coding: utf-8 -*-
import os

base_dir = os.path.dirname(os.path.abspath(__file__))
# 20130606_g1k_3202_samples_ped_population.txt was downloaded from
# https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/
ped_path = os.path.join(base_dir, "20130606_g1k_3202_samples_ped_population.txt")
panel_path = os.path.normpath(os.path.join(
    base_dir, "..", "01_assign_5fold",
    "integrated_call_samples_v3.20130502.ALL.panel"))
out_path = os.path.join(base_dir, "698_samples_ped_populations.txt")

panel_ids = {}
infile = open(panel_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    raw = line.rstrip("\r\n")
    if raw == "":
        continue
    panel_ids[raw.split("\t")[0]] = 1
infile.close()

infile = open(ped_path, "r", encoding="utf-8")
outfile = open(out_path, "w", encoding="utf-8", newline="\n")
outfile.write(infile.readline().rstrip("\r\n") + "\n")
for line in infile:
    raw = line.rstrip("\r\n")
    if raw == "":
        continue
    iid = raw.split()[1]
    if iid not in panel_ids:
        outfile.write(raw + "\n")
infile.close()
outfile.close()
