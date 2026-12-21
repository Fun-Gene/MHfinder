# -*- coding: utf-8 -*-
import os

base_dir = os.path.dirname(os.path.abspath(__file__))
panel_path = os.path.normpath(os.path.join(
    base_dir, "..", "01.Assign_2504_into_5_fold",
    "integrated_call_samples_v3.20130502.ALL.panel"))
ped698_path = os.path.join(base_dir, "698_samples_ped_populations.txt")
kin_path = os.path.join(base_dir, "kgp3202_king_all.kin0")
related_path = os.path.join(base_dir, "698_samples_with_4th_kinship_to_2504.txt")
pair_path = os.path.join(base_dir, "698_to_2504_4th_kinship_pairs.tsv")

# kinship >= 0.0221 is a 4th-degree or closer relationship
pop_2504 = {}
infile = open(panel_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    raw = line.rstrip("\r\n")
    if raw == "":
        continue
    parts = raw.split("\t")
    pop_2504[parts[0]] = parts[1]
infile.close()

pop_698 = {}
order_698 = []
infile = open(ped698_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    raw = line.rstrip("\r\n")
    if raw == "":
        continue
    parts = raw.split()
    pop_698[parts[1]] = parts[5]
    order_698.append(parts[1])
infile.close()

related_698 = {}
pair_698 = {}
infile = open(kin_path, "r", encoding="utf-8")
infile.readline()
for line in infile:
    raw = line.rstrip("\r\n")
    if raw == "":
        continue
    parts = raw.split("\t")
    kinship = float(parts[5])
    if kinship < 0.0221:
        continue
    if kinship < 0.0442:
        degree = "4th"
    elif kinship < 0.0884:
        degree = "3rd"
    elif kinship < 0.177:
        degree = "2nd"
    elif kinship >= 0.354:
        degree = "MZ"
    else:
        degree = "1st"
    iid1 = parts[0]
    iid2 = parts[1]
    if iid1 in pop_2504:
        pop1 = pop_2504[iid1]
        in2504_1 = 1
    else:
        pop1 = pop_698[iid1]
        in2504_1 = 0
    if iid2 in pop_2504:
        pop2 = pop_2504[iid2]
        in2504_2 = 1
    else:
        pop2 = pop_698[iid2]
        in2504_2 = 0
    if pop1 == pop2 and in2504_1 != in2504_2:
        if in2504_1 == 0:
            iid_698 = iid1
            iid_2504 = iid2
        else:
            iid_698 = iid2
            iid_2504 = iid1
        related_698[iid_698] = 1
        if iid_698 not in pair_698:
            pair_698[iid_698] = []
        pair_698[iid_698].append(iid_2504 + "\t" + parts[4] + "\t" + parts[5] + "\t" + degree)
infile.close()

outfile = open(related_path, "w", encoding="utf-8", newline="\n")
pairfile = open(pair_path, "w", encoding="utf-8", newline="\n")
pairfile.write("IID_698\tIID_2504\tIBS0\tKINSHIP\tDegree\n")
for iid in order_698:
    if iid in related_698:
        outfile.write(iid + "\n")
        for row in pair_698[iid]:
            pairfile.write(iid + "\t" + row + "\n")
outfile.close()
pairfile.close()
