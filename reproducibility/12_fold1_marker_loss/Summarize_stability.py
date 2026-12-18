import argparse
import os
import re
import sys
import numpy as np
import pandas as pd

# Evaluate marker-loss stability at the decision point k*.
# Part A compares all 3 seeds; Part B evaluates convergence on the first 1,000, 2,000, 5,000, and 10,000 draws of the primary seed.

parser = argparse.ArgumentParser(description='Stability table for random kept MHs at one decision point')
parser.add_argument('--seed-dir', action='append', required=True,
                    help='Result directory of one seed. Pass exactly 3 times; the first is used for the convergence check')
parser.add_argument('--k-star', type=int, required=True,
                    help='Retained marker count at which stability is evaluated')
parser.add_argument('--output', type=str, required=True,
                    help='Output xlsx path')
args = parser.parse_args()
if len(args.seed_dir) != 3:
    parser.error('--seed-dir must be given exactly 3 times')
if args.k_star < 1:
    parser.error('--k-star must be >= 1')
seed_dirs = args.seed_dir
k_star = args.k_star
output_path = args.output

def seed_number(path):
    matched = re.search(r'seed_(\d+)', path.replace('\\', '/'))
    if matched is None:
        return os.path.basename(path.rstrip('/\\'))
    return matched.group(1)

def read_metrics(seed_dir):
    metrics_path = os.path.join(seed_dir, f'kept_{k_star}', 'metrics.tsv')
    if not os.path.isfile(metrics_path):
        print('Missing file: ' + metrics_path)
        sys.exit(1)
    infile = open(metrics_path, 'r', encoding='utf-8')
    table = pd.read_csv(infile, sep='\t')
    infile.close()
    needed = ['ACC', 'Macro_F1', 'Macro_AUC', 'AUC_AMR']
    missing = [column for column in needed if column not in table.columns]
    if len(missing) > 0:
        print(metrics_path + ' is missing columns: ' + ', '.join(missing))
        sys.exit(1)
    return table

def quantile_parts(values):
    values = np.asarray(values, dtype=float)
    q25, median, q75, p5 = np.quantile(values, [0.25, 0.5, 0.75, 0.05])
    return float(median), float(q25), float(q75), float(p5), float(np.min(values))

tables = [read_metrics(seed_dir) for seed_dir in seed_dirs]
part_a_rows = []
for seed_index, table in enumerate(tables):
    acc_median, _, _, acc_p5, acc_min = quantile_parts(table['ACC'])
    part_a_rows.append({
        'Random Seed': f'Seed {seed_index + 1} ({seed_number(seed_dirs[seed_index])})',
        'A Priori Decision Point (k*)': k_star,
        'Median Accuracy (at k*)': acc_median,
        'Median Macro-F1 (at k*)': quantile_parts(table['Macro_F1'])[0],
        'Median Macro-AUC (at k*)': quantile_parts(table['Macro_AUC'])[0],
        'AMR Median AUC (at k*)': quantile_parts(table['AUC_AMR'])[0],
        'Accuracy P5 (at k*)': acc_p5,
        'Accuracy Sampled Min (at k*)': acc_min,
    })
numeric_columns = [
    'Median Accuracy (at k*)',
    'Median Macro-F1 (at k*)',
    'Median Macro-AUC (at k*)',
    'AMR Median AUC (at k*)',
    'Accuracy P5 (at k*)',
    'Accuracy Sampled Min (at k*)',
]
diff_row = {'Random Seed': 'Max |Diff| across 3 seeds', 'A Priori Decision Point (k*)': k_star}
for column in numeric_columns:
    values = [row[column] for row in part_a_rows]
    diff_row[column] = max(values) - min(values)
part_a_rows.append(diff_row)
for row in part_a_rows:
    for column in numeric_columns:
        row[column] = f'{row[column]:.4f}'

main_table = tables[0]
part_b_rows = []
for n_take in [1000, 2000, 5000, 10000]:
    n_used = min(n_take, len(main_table))
    acc_median, q25, q75, acc_p5, _ = quantile_parts(main_table['ACC'].iloc[:n_used])
    part_b_rows.append({
        'Evaluated Combinations (B)': n_used,
        'Median Accuracy': f'{acc_median:.4f}',
        'Accuracy IQR (Q25–Q75)': f'{q25:.4f}–{q75:.4f}',
        'Accuracy P5': f'{acc_p5:.4f}',
        'Median Macro-F1': f'{quantile_parts(main_table["Macro_F1"].iloc[:n_used])[0]:.4f}',
        'Median Macro-AUC': f'{quantile_parts(main_table["Macro_AUC"].iloc[:n_used])[0]:.4f}',
        'AMR Median AUC': f'{quantile_parts(main_table["AUC_AMR"].iloc[:n_used])[0]:.4f}',
    })

notes = [
    'Part A compares three independent random samples at the same retained marker count k*. Max |Diff| is the largest seed value minus the smallest seed value.',
    'Part B uses Seed 1 only, taking the first 1000, 2000, 5000 and 10000 rows in the order the subsets were drawn. If fewer rows exist, the row uses all of them.',
    'Median, P5 and Sampled Min describe the distribution across subsets. Sampled Min is the lowest value observed in that sample, not the minimum over every theoretical subset.',
]

os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
writer = pd.ExcelWriter(output_path, engine='openpyxl')
pd.DataFrame(part_a_rows).to_excel(writer, sheet_name='Stability', index=False, startrow=1)
pd.DataFrame(part_b_rows).to_excel(writer, sheet_name='Stability', index=False, startrow=8)
pd.DataFrame({'Note': notes}).to_excel(writer, sheet_name='Notes', index=False)
sheet = writer.sheets['Stability']
sheet.cell(row=1, column=1, value='Part A. Repeated simulations across 3 seeds')
sheet.cell(row=8, column=1, value=f'Part B. Convergence check at k = {k_star} (Seed 1)')
for sheet_name in ['Stability', 'Notes']:
    current = writer.sheets[sheet_name]
    for column_cells in current.columns:
        width = 12
        for cell in column_cells:
            if cell.value is not None:
                width = max(width, min(len(str(cell.value)) + 2, 78))
        current.column_dimensions[column_cells[0].column_letter].width = width
writer.close()
print(f'Wrote {output_path}')
print(f'k* = {k_star}; Seed 1 = {seed_number(seed_dirs[0])}; n = {len(main_table)}')
