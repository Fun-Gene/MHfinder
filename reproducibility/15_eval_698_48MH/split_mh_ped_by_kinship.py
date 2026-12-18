# -*- coding: utf-8 -*-
# Split each ped/map into two sample groups. MH list files are not copied.
# _619: in the 698 list and in the 4th-degree kinship list.
# _79: in the 698 list and outside that kinship list.

import os

base_dir = os.path.dirname(os.path.abspath(__file__))
kin_dir = os.path.normpath(os.path.join(base_dir, "..", "14_kinship_3202"))
pop_file = os.path.join(kin_dir, "698_samples_ped_populations.txt")
kin_file = os.path.join(kin_dir, "698_samples_with_4th_kinship_to_2504.txt")

pop = open(pop_file, "r", encoding="utf-8")
in698 = {}
for line in pop:
    cols = line.split()
    if len(cols) < 2 or cols[0] == "FamilyID":
        continue
    in698[cols[1]] = 1
pop.close()

kin = open(kin_file, "r", encoding="utf-8")
in_kin = {}
for line in kin:
    sid = line.strip()
    if sid != "":
        in_kin[sid] = 1
kin.close()

keep619 = {}
keep79 = {}
for sid in in698:
    if sid in in_kin:
        keep619[sid] = 1
    else:
        keep79[sid] = 1
print("698 samples: " + str(len(in698)))
print("kinship list: " + str(len(in_kin)))
print("619 group: " + str(len(keep619)))
print("79 group: " + str(len(keep79)))

prefixes = [
    "MH_for_haplostats",
    "MH_for_haplostats_del2MH",
    "MH_for_haplostats_impute3SNP",
]
groups = [["619", keep619], ["79", keep79]]

for prefix in prefixes:
    src = open(os.path.join(base_dir, prefix + ".map"), "r", encoding="utf-8")
    map_text = src.read()
    src.close()
    src = open(os.path.join(base_dir, prefix + ".ped"), "r", encoding="utf-8")
    ped_rows = []
    for line in src:
        cols = line.rstrip("\n").split("\t")
        if len(cols) > 1:
            ped_rows.append(cols)
    src.close()
    for tag, keep in groups:
        dst = open(os.path.join(base_dir, prefix + "_" + tag + ".map"), "w", encoding="utf-8")
        dst.write(map_text)
        dst.close()
        ped_out = os.path.join(base_dir, prefix + "_" + tag + ".ped")
        dst = open(ped_out, "w", encoding="utf-8")
        n = 0
        found = {}
        for row in ped_rows:
            if row[1] in keep:
                dst.write("\t".join(row) + "\n")
                found[row[1]] = 1
                n += 1
        dst.close()
        missing = 0
        for sid in keep:
            if sid not in found:
                missing += 1
                print("missing from ped: " + sid)
        print(prefix + "_" + tag + " samples " + str(n) + " missing " + str(missing))
        print("ped: " + ped_out)
