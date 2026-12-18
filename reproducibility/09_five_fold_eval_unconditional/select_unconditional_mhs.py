#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import pandas as pd

from core.scgwas_screen import SCGWASScreener

screener = SCGWASScreener()
here = os.path.dirname(os.path.abspath(__file__))
src_root = os.path.abspath(os.path.join(here, '..', '05_five_fold_scgwas'))
input_root = os.path.abspath(os.path.join(here, '..', '04_split_5fold_plink'))
p_threshold = 5e-8
ae_threshold = 3.0
window = 150
only_fold = os.environ.get('ONLY_FOLD')
fold_list = [int(only_fold)] if only_fold else [1, 2, 3, 4, 5]

for n in range(1, 6):
    os.makedirs(os.path.join(here, 'fold_' + str(n)), exist_ok=True)

for n in fold_list:
    fold_name = 'fold_' + str(n)
    input_prefix = os.path.join(input_root, fold_name, 'all_phase3_autosome_snv_clean_plink1_train')
    sample_info_path = os.path.join(input_root, fold_name, 'sample_info_train.tsv')
    mhs_file = os.path.join(src_root, fold_name, '02_candidate_MHs.txt')
    selected_ref = os.path.join(src_root, fold_name, '03_selected_MHs.txt')
    workdir = os.path.join(here, 'workdir', fold_name)
    out_path = os.path.join(here, fold_name, 'Selected_MHs_unconditional.txt')
    os.makedirs(workdir, exist_ok=True)

    targets = {}
    infile = open(selected_ref)
    for line in infile:
        if line.startswith('>'):
            pop = line[1:].strip().split('_')[0]
            targets[pop] = targets.get(pop, 0) + 1
    infile.close()

    sample_info_df = pd.read_table(sample_info_path)
    sample_for_phase = sample_info_df.iloc[:, 1:3]
    pops = sorted(sample_info_df.iloc[:, 2].unique().tolist())

    pop_rows = {}
    sig_snps = set()
    for pop in pops:
        gwas_path = os.path.join(src_root, fold_name, 'workdir', 'SCGWAS_' + pop + '_1.assoc.logistic')
        rows = []
        infile = open(gwas_path)
        infile.readline()
        for line in infile:
            cols = line.split()
            if len(cols) < 12 or cols[11] == 'NA':
                continue
            pval = float(cols[11])
            if pval < p_threshold:
                chrom = cols[0]
                snp = cols[1]
                bp = int(cols[2])
                chr_num = int(chrom) if chrom.isdigit() else 10 ** 9
                rows.append((pval, chr_num, bp, snp, chrom))
                sig_snps.add(snp)
        infile.close()
        rows.sort(key=lambda r: (r[0], r[1], r[2]))
        pop_rows[pop] = rows
        print(fold_name + ' ' + pop + ': significant SNPs ' + str(len(rows)) + ', target ' + str(targets.get(pop, 0)), flush=True)

    snp_to_mhs = {}
    infile = open(mhs_file)
    infile.readline()
    for line in infile:
        parts = line.strip().split('|')
        if len(parts) < 2:
            continue
        mh = tuple(parts[1].split('-'))
        for snp in mh:
            if snp in sig_snps:
                if snp not in snp_to_mhs:
                    snp_to_mhs[snp] = []
                snp_to_mhs[snp].append(mh)
    infile.close()

    os.chdir(workdir)
    outfile = open(out_path, 'w')
    for pop in pops:
        rows = pop_rows[pop]
        target = targets.get(pop, 0)
        excluded = set()
        n_keep = 0
        for pval, chr_num, bp, snp, chrom in rows:
            if n_keep >= target:
                break
            if snp in excluded:
                continue
            mhs = snp_to_mhs.get(snp)
            if not mhs:
                excluded.add(snp)
                continue
            print(fold_name + ' ' + pop + ': check ' + snp, flush=True)
            records = screener._phase_mhs(mhs, input_prefix, sample_for_phase)
            records = screener._compute_Ae(records)
            records = screener._compute_In(records)
            kept = []
            for record in records:
                if record['mean_Ae'] >= ae_threshold:
                    kept.append(record)
            if len(kept) == 0:
                excluded.add(snp)
                print(fold_name + ' ' + pop + ': ' + snp + ' failed Ae', flush=True)
                continue
            best = kept[0]
            for record in kept[1:]:
                best_key = (-best['In'], len(best['mh']), best['mh'][0])
                record_key = (-record['In'], len(record['mh']), record['mh'][0])
                if record_key < best_key:
                    best = record
            n_keep += 1
            marker_name = 'Unconditional_' + pop + '_' + str(n_keep)
            outfile.write('>' + marker_name + '\n*' + snp + '\t' + chrom + '\t' + best['ae_text'] + '\tIn=' + str(best['In']) + '\n' + '\t'.join(best['mh']) + '\n')
            outfile.flush()
            for other_pval, other_chr_num, other_bp, other_snp, other_chrom in rows:
                if other_chrom == chrom and abs(other_bp - bp) <= window:
                    excluded.add(other_snp)
            print(fold_name + ' ' + pop + ': selected ' + marker_name + ' ' + snp + ' (' + str(n_keep) + '/' + str(target) + ')', flush=True)
        if n_keep < target:
            print(fold_name + ' ' + pop + ': kept ' + str(n_keep) + ', target ' + str(target), flush=True)
    outfile.close()
    print(fold_name + ': wrote ' + out_path, flush=True)
