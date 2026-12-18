import os
from openpyxl import Workbook

script_dir = os.path.dirname(os.path.abspath(__file__))
base_dir = os.path.join(script_dir, '..', '05_five_fold_scgwas', 'fold_1')
screen_dir = os.path.join(script_dir, 'fold_1')
base_snplist = os.path.join(base_dir, '01_filtered_snps.snplist')
base_candidates = os.path.join(base_dir, '02_candidate_MHs.txt')

# Ae and r2 did not rerun the MAF filter, so they use the baseline SNP list.
# Ae also reused the baseline candidate MH file.
cases = [
    ('maf_0.1_r2_0.8_ae_3', base_snplist, base_candidates, os.path.join(base_dir, '03_selected_MHs.txt')),
    ('maf_0.05', os.path.join(screen_dir, 'maf0.05', '01_filtered_snps.snplist'), os.path.join(screen_dir, 'maf0.05', '02_candidate_MHs.txt'), os.path.join(screen_dir, 'maf0.05', '03_selected_MHs.txt')),
    ('maf_0.01', os.path.join(screen_dir, 'maf0.01', '01_filtered_snps.snplist'), os.path.join(screen_dir, 'maf0.01', '02_candidate_MHs.txt'), os.path.join(screen_dir, 'maf0.01', '03_selected_MHs.txt')),
    ('r2_1', base_snplist, os.path.join(screen_dir, 'r2_1', '02_candidate_MHs.txt'), os.path.join(screen_dir, 'r2_1', '03_selected_MHs.txt')),
    ('r2_0.5', base_snplist, os.path.join(screen_dir, 'r2_0.5', '02_candidate_MHs.txt'), os.path.join(screen_dir, 'r2_0.5', '03_selected_MHs.txt')),
    ('r2_0.2', base_snplist, os.path.join(screen_dir, 'r2_0.2', '02_candidate_MHs.txt'), os.path.join(screen_dir, 'r2_0.2', '03_selected_MHs.txt')),
    ('ae_4', base_snplist, base_candidates, os.path.join(screen_dir, 'ae_4', '03_selected_MHs.txt')),
    ('ae_2', base_snplist, base_candidates, os.path.join(screen_dir, 'ae_2', '03_selected_MHs.txt')),
    ('ae_none', base_snplist, base_candidates, os.path.join(screen_dir, 'ae_none', '03_selected_MHs.txt')),
]

rows = []
for label, snp_path, cand_path, sel_path in cases:
    n_snps = 0
    infile = open(snp_path)
    for line in infile:
        if line.strip() != '':
            n_snps += 1
    infile.close()

    n_candidates = 0
    infile = open(cand_path)
    first = True
    for line in infile:
        if line.strip() == '':
            continue
        if first:
            first = False
            if line.startswith('chr|'):
                continue
        n_candidates += 1
    infile.close()

    n_selected = 0
    infile = open(sel_path)
    for line in infile:
        if line.startswith('>'):
            n_selected += 1
    infile.close()

    rows.append({
        'parameter': label,
        'step1_SNPs': n_snps,
        'step2_MHs': n_candidates,
        'step3_selected_MHs': n_selected,
    })

out_path = os.path.join(script_dir, 'fold1_step_counts.xlsx')
workbook = Workbook()
sheet = workbook.active
headers = ['parameter', 'step1_SNPs', 'step2_MHs', 'step3_selected_MHs']
sheet.append(headers)
for row in rows:
    sheet.append([row[name] for name in headers])
workbook.save(out_path)
print('Wrote %s' % out_path)
