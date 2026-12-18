#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Greedy max-In baseline. Keep markers with mean_Ae >= 3, then pick non-overlapping
markers until the count matches 03_selected_MHs.txt. No command-line arguments.
"""

import os
import sys

base_dir = os.path.dirname(os.path.abspath(__file__))
ref_root = os.path.normpath(os.path.join(base_dir, "..", "05_five_fold_scgwas"))
bim_path = os.path.normpath(os.path.join(
    base_dir, "..", "02_preprocess_1kgp3", "all_phase3_autosome_snv_clean_plink1.bim"))
ae_min = 3.0

fold_markers = []
fold_target = []
need_snps = set()

for fold_id in [1, 2, 3, 4, 5]:
    ref_path = os.path.join(ref_root, "fold_" + str(fold_id), "03_selected_MHs.txt")
    infile = open(ref_path, "r", encoding="utf-8")
    n_ref_lines = 0
    for line in infile:
        if line.strip() != "":
            n_ref_lines += 1
    infile.close()
    if n_ref_lines % 3 != 0:
        print("Reference line count is not a multiple of 3: " + ref_path, flush=True)
        sys.exit(1)
    fold_target.append(n_ref_lines // 3)

    cand_path = os.path.join(base_dir, "fold_" + str(fold_id), "All_candicate_MHs_In_avgAe.txt")
    infile = open(cand_path, "r", encoding="utf-8")
    header = infile.readline().rstrip("\n").split("\t")
    if header != ["MH", "In", "mean_Ae", "Ae_AFR", "Ae_AMR", "Ae_EAS", "Ae_EUR", "Ae_SAS"]:
        print("Unexpected header: " + cand_path, flush=True)
        infile.close()
        sys.exit(1)
    markers = []
    for line in infile:
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 8 or parts[2] == "NA":
            continue
        if float(parts[2]) < ae_min:
            continue
        snps = parts[0].split("-")
        ae_text = (
            "Ae(AFR)=" + parts[3] + ", Ae(AMR)=" + parts[4] + ", Ae(EAS)=" + parts[5]
            + ", Ae(EUR)=" + parts[6] + ", Ae(SAS)=" + parts[7])
        markers.append((float(parts[1]), parts[1], parts[0], tuple(snps), ae_text))
        for snp in snps:
            need_snps.add(snp)
    infile.close()
    fold_markers.append(markers)
    print("fold %d kept %d markers with mean_Ae >= 3; target %d" % (
        fold_id, len(markers), fold_target[-1]), flush=True)

print("Looking up coordinates for %d SNPs." % len(need_snps), flush=True)
snp_pos = {}
infile = open(bim_path, "r", encoding="utf-8")
n_bim = 0
for line in infile:
    n_bim += 1
    if n_bim % 10000000 == 0:
        print("Scanned %d bim rows, found %d / %d SNPs." % (n_bim, len(snp_pos), len(need_snps)), flush=True)
    parts = line.split()
    snp = parts[1]
    if snp not in need_snps:
        continue
    if snp in snp_pos:
        print("Duplicate SNP in bim: " + snp, flush=True)
        infile.close()
        sys.exit(1)
    snp_pos[snp] = (parts[0], int(parts[3]))
    if len(snp_pos) == len(need_snps):
        break
infile.close()
if len(snp_pos) != len(need_snps):
    missing = None
    for snp in need_snps:
        if snp not in snp_pos:
            missing = snp
            break
    print("SNP not found in bim: " + missing, flush=True)
    sys.exit(1)

for fold_i in range(5):
    fold_id = fold_i + 1
    ranked = []
    for in_value, in_text, name, snps, ae_text in fold_markers[fold_i]:
        chrom = None
        start = None
        end = None
        for snp in snps:
            snp_chr, snp_bp = snp_pos[snp]
            if chrom is None:
                chrom = snp_chr
            elif snp_chr != chrom:
                print("Marker spans more than one chromosome: " + name, flush=True)
                sys.exit(1)
            if start is None or snp_bp < start:
                start = snp_bp
            if end is None or snp_bp > end:
                end = snp_bp
        ranked.append((in_value, len(snps), name, in_text, snps, ae_text, chrom, start, end))
    # Higher In first. Equal In: fewer SNPs, then alphabetical marker name.
    ranked.sort(key=lambda item: (-item[0], item[1], item[2]))

    chosen = []
    used_ranges = []
    for item in ranked:
        chrom = item[6]
        start = item[7]
        end = item[8]
        overlapped = False
        for used_chr, used_start, used_end in used_ranges:
            if chrom == used_chr and start <= used_end and used_start <= end:
                overlapped = True
                break
        if overlapped:
            continue
        chosen.append(item)
        used_ranges.append((chrom, start, end))
        if len(chosen) == fold_target[fold_i]:
            break
    if len(chosen) < fold_target[fold_i]:
        print("fold %d only found %d non-overlapping markers, need %d." % (
            fold_id, len(chosen), fold_target[fold_i]), flush=True)
        sys.exit(1)

    out_path = os.path.join(base_dir, "fold_" + str(fold_id), "Selected_MHs_maxIn.txt")
    outfile = open(out_path, "w", encoding="utf-8")
    for i in range(len(chosen)):
        in_value, n_snps, name, in_text, snps, ae_text, chrom, start, end = chosen[i]
        # Second line keeps chr, Ae, and In. There is no index SNP in this baseline.
        outfile.write(">maxIn_" + str(i + 1) + "\n")
        outfile.write(chrom + "\t" + ae_text + "\tIn=" + in_text + "\n")
        outfile.write("\t".join(snps) + "\n")
    outfile.close()
    print("Wrote " + out_path, flush=True)

print("Finished.", flush=True)
