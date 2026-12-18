# -*- coding: utf-8 -*-
# Write sample_Info tables: FID is 0, IID the sample, population the superpopulation.
# _619 are the 698 samples that also sit in the 4th-degree kinship list.
# _79 are the 698 samples outside that list.

import os

base_dir = os.path.dirname(os.path.abspath(__file__))
kin_dir = os.path.normpath(os.path.join(base_dir, "..", "14_kinship_3202"))
pop_file = os.path.join(kin_dir, "698_samples_ped_populations.txt")
kin_file = os.path.join(kin_dir, "698_samples_with_4th_kinship_to_2504.txt")
out619 = os.path.join(base_dir, "sample_Info_619.tsv")
out79 = os.path.join(base_dir, "sample_Info_79.tsv")

kin = open(kin_file, "r", encoding="utf-8")
in_kin = {}
for line in kin:
    sid = line.strip()
    if sid != "":
        in_kin[sid] = 1
kin.close()

src = open(pop_file, "r", encoding="utf-8")
rows619 = []
rows79 = []
for line in src:
    cols = line.split()
    if len(cols) < 7 or cols[0] == "FamilyID":
        continue
    sid = cols[1]
    superpop = cols[6]
    row = "0\t" + sid + "\t" + superpop
    if sid in in_kin:
        rows619.append(row)
    else:
        rows79.append(row)
src.close()

out = open(out619, "w", encoding="utf-8")
out.write("FID\tIID\tpopulation\n")
for row in rows619:
    out.write(row + "\n")
out.close()

out = open(out79, "w", encoding="utf-8")
out.write("FID\tIID\tpopulation\n")
for row in rows79:
    out.write(row + "\n")
out.close()

print("619 samples: " + str(len(rows619)))
print("79 samples: " + str(len(rows79)))
print("wrote " + out619)
print("wrote " + out79)
