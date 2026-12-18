# -*- coding: utf-8 -*-
# Three companion sets for the current haplo.stats ped/map.
# del3SNP drops the absent SNPs from the MH list.
# del2MH drops every MH that contains them, and drops the other SNPs in those MHs from ped/map.
# impute3SNP copies the MH list and fills the absent SNPs with the ALFA Total major allele.

import os

base_dir = os.path.dirname(os.path.abspath(__file__))
mh_file = os.path.join(base_dir, "03_selected_MHs_renamed.txt")
map_file = os.path.join(base_dir, "MH_for_haplostats.map")
ped_file = os.path.join(base_dir, "MH_for_haplostats.ped")
note_file = os.path.join(base_dir, "MH_for_haplostats_allele_note.tsv")
alfa_file = os.path.join(base_dir, "MH_absent_alfa_freq.tsv")
del3_mh = os.path.join(base_dir, "03_selected_MHs_renamed_del3SNP.txt")
del2_mh = os.path.join(base_dir, "03_selected_MHs_renamed_del2MH.txt")
del2_map = os.path.join(base_dir, "MH_for_haplostats_del2MH.map")
del2_ped = os.path.join(base_dir, "MH_for_haplostats_del2MH.ped")
imp_mh = os.path.join(base_dir, "03_selected_MHs_renamed_impute3SNP.txt")
imp_map = os.path.join(base_dir, "MH_for_haplostats_impute3SNP.map")
imp_ped = os.path.join(base_dir, "MH_for_haplostats_impute3SNP.ped")

src = open(mh_file, "r", encoding="utf-8")
mh_text = src.read()
src.close()
mh_lines = [line.rstrip("\n") for line in mh_text.splitlines() if line.strip() != ""]
groups = []
i = 0
while i + 2 < len(mh_lines):
    groups.append([mh_lines[i], mh_lines[i + 1], mh_lines[i + 2].split()])
    i += 3
print("groups: " + str(len(groups)))

note = open(note_file, "r", encoding="utf-8")
absent = {}
for line in note:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 2 or cols[0] == "rsid":
        continue
    if cols[1] == "absent":
        absent[cols[0]] = 1
note.close()
print("absent SNPs: " + str(len(absent)))

alfa = open(alfa_file, "r", encoding="utf-8")
major = {}
major_n = {}
coord = {}
for line in alfa:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 7 or cols[0] == "rsid" or cols[4] != "Total":
        continue
    count = int(cols[6])
    if cols[0] not in major_n or count > major_n[cols[0]]:
        major_n[cols[0]] = count
        major[cols[0]] = cols[5]
        coord[cols[0]] = [cols[1], cols[2]]
alfa.close()
for rsid in absent:
    print(rsid + " major " + major[rsid] + " n " + str(major_n[rsid]))

map_in = open(map_file, "r", encoding="utf-8")
map_rows = []
rs_at = {}
for line in map_in:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 4:
        continue
    rs_at[cols[1]] = len(map_rows)
    map_rows.append(cols)
map_in.close()
print("map SNPs: " + str(len(map_rows)))

ped_in = open(ped_file, "r", encoding="utf-8")
ped_rows = []
for line in ped_in:
    cols = line.rstrip("\n").split("\t")
    if len(cols) > 0:
        ped_rows.append(cols)
ped_in.close()
print("ped samples: " + str(len(ped_rows)))

out = open(del3_mh, "w", encoding="utf-8")
n_del3 = 0
for name, info, snps in groups:
    kept = []
    for snp in snps:
        if snp in absent:
            n_del3 += 1
        else:
            kept.append(snp)
    out.write(name + "\n")
    out.write(info + "\n")
    out.write("\t".join(kept) + "\n")
out.close()
print("del3SNP removed ids: " + str(n_del3))
print("list: " + del3_mh)

drop_snps = {}
drop_names = []
for name, info, snps in groups:
    hit = False
    for snp in snps:
        if snp in absent:
            hit = True
    if hit:
        drop_names.append(name[1:])
        for snp in snps:
            drop_snps[snp] = 1
for name, info, snps in groups:
    hit = False
    for snp in snps:
        if snp in absent:
            hit = True
    if hit:
        continue
    for snp in snps:
        if snp in drop_snps:
            print("shared SNP also in a kept group: " + snp)

out = open(del2_mh, "w", encoding="utf-8")
n_del2_groups = 0
for name, info, snps in groups:
    hit = False
    for snp in snps:
        if snp in absent:
            hit = True
    if hit:
        n_del2_groups += 1
        continue
    out.write(name + "\n")
    out.write(info + "\n")
    out.write("\t".join(snps) + "\n")
out.close()

keep_i = []
for i, cols in enumerate(map_rows):
    if cols[1] not in drop_snps:
        keep_i.append(i)
map_out = open(del2_map, "w", encoding="utf-8")
for i in keep_i:
    map_out.write("\t".join(map_rows[i]) + "\n")
map_out.close()
ped_out = open(del2_ped, "w", encoding="utf-8")
for row in ped_rows:
    new = row[:6]
    for i in keep_i:
        new.append(row[6 + 2 * i])
        new.append(row[6 + 2 * i + 1])
    ped_out.write("\t".join(new) + "\n")
ped_out.close()
print("del2MH groups dropped: " + str(n_del2_groups) + " " + ",".join(drop_names))
print("del2MH SNPs removed: " + str(len(drop_snps)))
print("del2MH SNPs kept: " + str(len(keep_i)))
print("map: " + del2_map)
print("ped: " + del2_ped)
print("list: " + del2_mh)

dst = open(imp_mh, "w", encoding="utf-8")
dst.write(mh_text)
dst.close()

seen = {}
snp_order = []
for name, info, snps in groups:
    for snp in snps:
        if snp not in seen:
            seen[snp] = 1
            snp_order.append(snp)
map_out = open(imp_map, "w", encoding="utf-8")
for snp in snp_order:
    if snp in rs_at:
        map_out.write("\t".join(map_rows[rs_at[snp]]) + "\n")
    else:
        chrom, pos = coord[snp]
        map_out.write("\t".join([chrom, snp, "0", pos]) + "\n")
map_out.close()
ped_out = open(imp_ped, "w", encoding="utf-8")
for row in ped_rows:
    new = row[:6]
    for snp in snp_order:
        if snp in rs_at:
            i = rs_at[snp]
            new.append(row[6 + 2 * i])
            new.append(row[6 + 2 * i + 1])
        else:
            new.append(major[snp])
            new.append(major[snp])
    ped_out.write("\t".join(new) + "\n")
ped_out.close()
print("impute3SNP SNPs: " + str(len(snp_order)))
print("map: " + imp_map)
print("ped: " + imp_ped)
print("list: " + imp_mh)
