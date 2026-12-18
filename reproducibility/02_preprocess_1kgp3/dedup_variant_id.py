# -*- coding: utf-8 -*-
# The pvar must be sorted by chromosome and position. Only column 3 is changed.
# Step 1. CHR:POS:REF:ALT is the temporary name. At a position with several records:
#   different REF/ALT: delete every record (multiallelic).
#   same REF/ALT: compare the 2504 genotypes. Identical copies: keep one, rename the
#   extras to name#2, name#3, ... and delete those. Different copies: delete every record.
#   A deleted ID must not be "." or a name still used by a kept record.
# Step 2. On a kept record, replace the real ID with CHR:POS:REF:ALT when that ID
#   is "." or appears more than once in the original file.

import os
import subprocess
import sys

base_dir = os.path.dirname(os.path.abspath(__file__))
pvar_path = os.path.join(base_dir, "all_phase3_autosome_snv.pvar")
pfile_prefix = os.path.join(base_dir, "all_phase3_autosome_snv")
out_pvar_path = os.path.join(base_dir, "all_phase3_autosome_snv_dedupID.pvar")
exclude_path = os.path.join(base_dir, "all_phase3_autosome_snv_exclude.txt")
range_path = os.path.join(base_dir, "_dedup_same_allele.bed")
cmp_prefix = os.path.join(base_dir, "_dedup_same_allele")

id_count = {}
multi = []
group = []
prev = None
infile = open(pvar_path, "r", encoding="utf-8")
for line in infile:
    if line == "" or line[0] == "#":
        continue
    parts = line.rstrip("\r\n").split("\t")
    vid = parts[2]
    if vid != ".":
        id_count[vid] = id_count.get(vid, 0) + 1
    key = (parts[0], parts[1])
    if prev is not None and key[0] == prev[0] and int(key[1]) < int(prev[1]):
        infile.close()
        sys.exit("pvar is not sorted at " + key[0] + ":" + key[1])
    if key != prev:
        if len(group) > 1:
            multi.append(group)
        group = [(vid, parts[3], parts[4], parts[0], parts[1])]
        prev = key
    else:
        group.append((vid, parts[3], parts[4], parts[0], parts[1]))
if len(group) > 1:
    multi.append(group)
infile.close()

dup_ids = set()
for vid, n in id_count.items():
    if n > 1:
        dup_ids.add(vid)
id_count = {}

same_allele = []
for rows in multi:
    alleles = set()
    for vid, ref, alt, chrom, pos in rows:
        alleles.add((ref, alt))
    if len(alleles) == 1:
        same_allele.append(rows)

geno = {}
if len(same_allele) > 0:
    range_file = open(range_path, "w", encoding="utf-8", newline="\n")
    for rows in same_allele:
        chrom = rows[0][3]
        pos = rows[0][4]
        range_file.write(chrom + " " + pos + " " + pos + "\n")
    range_file.close()
    subprocess.run([
        "plink2",
        "--pfile", pfile_prefix,
        "--extract", "bed1", range_path,
        "--export", "vcf",
        "--out", cmp_prefix,
    ], check=True)
    vcf_path = cmp_prefix + ".vcf"
    vcf = open(vcf_path, "r", encoding="utf-8")
    for line in vcf:
        if line == "" or line[0] == "#":
            continue
        parts = line.rstrip("\r\n").split("\t")
        gt = "\t".join(parts[9:])
        key = (parts[0], parts[1], parts[3], parts[4])
        if key not in geno:
            geno[key] = []
        geno[key].append(gt)
    vcf.close()
    os.remove(range_path)
    os.remove(vcf_path)
    os.remove(cmp_prefix + ".log")

plan = {}
n_multi_pos = 0
n_multi_allele = 0
n_same_gt = 0
n_diff_gt = 0
for rows in multi:
    n_multi_pos = n_multi_pos + 1
    chrom = rows[0][3]
    pos = rows[0][4]
    alleles = set()
    for vid, ref, alt, row_chrom, row_pos in rows:
        alleles.add((ref, alt))
    actions = []
    if len(alleles) > 1:
        n_multi_allele = n_multi_allele + 1
        for vid, ref, alt, row_chrom, row_pos in rows:
            actions.append([chrom + ":" + pos + ":" + ref + ":" + alt, True])
    else:
        ref = rows[0][1]
        alt = rows[0][2]
        copies = geno.get((chrom, pos, ref, alt))
        if copies is None or len(copies) != len(rows):
            sys.exit("genotype export does not match " + chrom + ":" + pos)
        same = True
        for gt in copies:
            if gt != copies[0]:
                same = False
        base = chrom + ":" + pos + ":" + ref + ":" + alt
        if same:
            n_same_gt = n_same_gt + 1
            keep_i = 0
            i = 0
            for vid, ref, alt, row_chrom, row_pos in rows:
                if vid != ".":
                    keep_i = i
                    break
                i = i + 1
            extra_n = 2
            i = 0
            for vid, ref, alt, row_chrom, row_pos in rows:
                if i == keep_i:
                    if vid == "." or vid in dup_ids:
                        actions.append([base, False])
                    else:
                        actions.append([vid, False])
                else:
                    actions.append([base + "#" + str(extra_n), True])
                    extra_n = extra_n + 1
                i = i + 1
        else:
            n_diff_gt = n_diff_gt + 1
            for vid, ref, alt, row_chrom, row_pos in rows:
                actions.append([base, True])
    plan[(chrom, pos)] = actions

cursor = {}
used_kept = set()
exclude_ids = set()
n_renamed = 0
n_exclude_rows = 0
infile = open(pvar_path, "r", encoding="utf-8")
outfile = open(out_pvar_path, "w", encoding="utf-8", newline="\n")
for line in infile:
    line = line.rstrip("\r\n")
    if line == "" or line[0] == "#":
        outfile.write(line + "\n")
        continue
    parts = line.split("\t")
    vid = parts[2]
    chrom = parts[0]
    pos = parts[1]
    ref = parts[3]
    alt = parts[4]
    key = (chrom, pos)
    if key not in plan:
        if vid == "." or vid in dup_ids:
            new_id = chrom + ":" + pos + ":" + ref + ":" + alt
        else:
            new_id = vid
        delete = False
    else:
        i = cursor.get(key, 0)
        cursor[key] = i + 1
        new_id = plan[key][i][0]
        delete = plan[key][i][1]
    if delete:
        base = chrom + ":" + pos + ":" + ref + ":" + alt
        n = 2
        while new_id in used_kept:
            new_id = base + "#" + str(n)
            n = n + 1
        exclude_ids.add(new_id)
        n_exclude_rows = n_exclude_rows + 1
    else:
        if new_id in exclude_ids:
            new_id = new_id + "#kept"
        used_kept.add(new_id)
    if new_id != vid:
        n_renamed = n_renamed + 1
    parts[2] = new_id
    outfile.write("\t".join(parts) + "\n")
infile.close()
outfile.close()

exclude_file = open(exclude_path, "w", encoding="utf-8", newline="\n")
for vid in sorted(exclude_ids):
    exclude_file.write(vid + "\n")
exclude_file.close()

print("positions with multiple records: " + str(n_multi_pos))
print("multiallelic positions, all deleted: " + str(n_multi_allele))
print("same genotype, extras deleted: " + str(n_same_gt))
print("different genotype, all deleted: " + str(n_diff_gt))
print("duplicate real IDs: " + str(len(dup_ids)))
print("renamed rows: " + str(n_renamed))
print("rows marked for deletion: " + str(n_exclude_rows))
print("IDs in exclude file: " + str(len(exclude_ids)))
print(out_pvar_path)
print(exclude_path)

