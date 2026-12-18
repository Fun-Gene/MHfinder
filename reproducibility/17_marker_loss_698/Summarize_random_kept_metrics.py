import argparse
import os
import re
import sys
from math import comb
import numpy as np
import pandas as pd

# Read one seed of random-kept results and write S4A and S4B.
# Suggested k is the smallest retained count that meets both rules: median Macro-F1 >= 0.9500 and median AUC >= 0.9850 for every population.
# Medians are compared after rounding to 4 decimal places, matching the values printed in the table.

parser = argparse.ArgumentParser(description='Summarize one seed of random kept MH metrics into Supplementary Table 4')
parser.add_argument('--accuracy-file', type=str, required=True,
                    help='Full-marker accuracy text, for example fold_1_leakage_free_accuracy.txt')
parser.add_argument('--metrics-xlsx', type=str, required=True,
                    help='Full-marker metrics workbook with confidence intervals')
parser.add_argument('--seed-dir', type=str, required=True,
                    help='Result directory of one seed')
parser.add_argument('--output', type=str, required=True,
                    help='Output xlsx path')
parser.add_argument('--min-macro-f1', type=float, default=0.9500,
                    help='Suggested k requires median Macro-F1 at least this value (default: 0.9500)')
parser.add_argument('--min-pop-auc', type=float, default=0.9850,
                    help='Suggested k requires every superpopulation median AUC at least this value (default: 0.9850)')
args = parser.parse_args()
accuracy_file = args.accuracy_file
metrics_xlsx = args.metrics_xlsx
seed_dir = args.seed_dir
output_path = args.output
min_macro_f1 = args.min_macro_f1
min_pop_auc = args.min_pop_auc

def read_table(path):
    infile = open(path, 'r', encoding='utf-8')
    table = pd.read_csv(infile, sep='\t')
    infile.close()
    return table

def point_estimate(text):
    # A cell looks like 0.9982 (0.9941-1.0000). Keep only the point estimate before the parenthesis.
    matched = re.match(r'\s*([0-9]*\.?[0-9]+)', str(text))
    if matched is None:
        print('Cannot read a point estimate from: ' + str(text))
        sys.exit(1)
    return float(matched.group(1))

def quantile_parts(values):
    values = np.asarray(values, dtype=float)
    q25, median, q75, p5 = np.quantile(values, [0.25, 0.5, 0.75, 0.05])
    return float(median), float(q25), float(q75), float(p5), float(np.min(values))

def format_summary(values):
    median, q25, q75, p5, sampled_min = quantile_parts(values)
    return f'{median:.4f} ({q25:.4f}–{q75:.4f}; {p5:.4f}; {sampled_min:.4f})'

def seed_number(path):
    matched = re.search(r'seed_(\d+)', path.replace('\\', '/'))
    if matched is None:
        return os.path.basename(path.rstrip('/\\'))
    return matched.group(1)

infile = open(accuracy_file, 'r', encoding='utf-8')
accuracy_text = infile.read().strip()
infile.close()
full_accuracy = point_estimate(accuracy_text)

infile = open(metrics_xlsx, 'rb')
full_metrics = pd.read_excel(infile)
infile.close()
if 'Group' not in full_metrics.columns:
    print('Full-marker workbook has no Group column')
    sys.exit(1)

population_names = []
full_auc = {}
full_macro = {}
full_weighted = {}
for _, row in full_metrics.iterrows():
    group = str(row['Group'])
    auc_value = point_estimate(row['AUC (95% CI)'])
    f1_value = point_estimate(row['F1 (95% CI)'])
    if group.startswith('Macro'):
        full_macro = {'AUC': auc_value, 'F1': f1_value}
    elif group.startswith('Class-weighted'):
        full_weighted = {'AUC': auc_value, 'F1': f1_value}
    else:
        pop_name = group.split(' ')[0]
        population_names.append(pop_name)
        full_auc[pop_name] = auc_value
if len(population_names) == 0 or len(full_macro) == 0 or len(full_weighted) == 0:
    print('Full-marker workbook is missing population, macro, or weighted rows')
    sys.exit(1)

marker_file = ''
for dirpath, _, filenames in os.walk(seed_dir):
    if 'predictions.npz' in filenames:
        marker_file = os.path.join(dirpath, 'predictions.npz')
        break
if marker_file == '':
    print('No predictions.npz under the Seed 1 directory, so the marker count is unknown')
    sys.exit(1)
marker_store = np.load(marker_file)
n_markers = int(len(marker_store['markers']))
marker_store.close()

summary_columns = ['ACC', 'Macro_AUC', 'Weighted_AUC', 'Macro_F1', 'Weighted_F1'] + [f'AUC_{name}' for name in population_names]
kept_cache = {}

def load_kept(seed_dir, k):
    key = (seed_dir, k)
    if key in kept_cache:
        return kept_cache[key]
    if k == n_markers:
        one = {
            'ACC': np.array([full_accuracy]),
            'Macro_AUC': np.array([full_macro['AUC']]),
            'Weighted_AUC': np.array([full_weighted['AUC']]),
            'Macro_F1': np.array([full_macro['F1']]),
            'Weighted_F1': np.array([full_weighted['F1']]),
        }
        for name in population_names:
            one[f'AUC_{name}'] = np.array([full_auc[name]])
        kept_cache[key] = one
        return one
    metrics_path = os.path.join(seed_dir, f'kept_{k}', 'metrics.tsv')
    if not os.path.isfile(metrics_path):
        kept_cache[key] = None
        return None
    table = read_table(metrics_path)
    missing = [c for c in summary_columns if c not in table.columns]
    if len(missing) > 0:
        print(metrics_path + ' is missing columns: ' + ', '.join(missing))
        sys.exit(1)
    loaded = {}
    for column in summary_columns:
        loaded[column] = table[column].to_numpy(dtype=float)
    kept_cache[key] = loaded
    return loaded

s4a_rows = []
s4b_rows = []
rule_rows = []
for k in range(n_markers, 0, -1):
    loaded = load_kept(seed_dir, k)
    if loaded is None:
        print(f'No kept_{k}; that row was skipped')
        continue
    n_evaluated = int(len(loaded['ACC']))
    n_possible = comb(n_markers, k)
    if n_evaluated == n_possible:
        sampling_mode = 'Exhaustive'
    else:
        sampling_mode = f'Random unique ({n_evaluated:,})'
    macro_f1_median = round(quantile_parts(loaded['Macro_F1'])[0], 4)
    pop_median = {}
    for name in population_names:
        pop_median[name] = round(quantile_parts(loaded[f'AUC_{name}'])[0], 4)
    lowest_pop = min(population_names, key=lambda name: pop_median[name])
    meets_rule = (macro_f1_median >= min_macro_f1) and (pop_median[lowest_pop] >= min_pop_auc)
    rule_rows.append({
        'k': k,
        'macro_f1': macro_f1_median,
        'lowest_pop': lowest_pop,
        'lowest_auc': pop_median[lowest_pop],
        'meets_rule': meets_rule,
    })
    s4a_rows.append({
        'Retained MHs (k)': k,
        'Total Possible Combinations': n_possible,
        'Evaluated Combinations (N)': n_evaluated,
        'Sampling Mode': sampling_mode,
        'Overall Accuracy': format_summary(loaded['ACC']),
        'Macro-AUC': format_summary(loaded['Macro_AUC']),
        'Macro-F1': format_summary(loaded['Macro_F1']),
        'Weighted-AUC': format_summary(loaded['Weighted_AUC']),
        'Weighted-F1': format_summary(loaded['Weighted_F1']),
    })
    pop_row = {
        'Retained MHs (k)': k,
        'Evaluated Combinations (N)': n_evaluated,
        'Sampling Mode': sampling_mode,
    }
    for name in population_names:
        pop_row[f'{name} AUC'] = format_summary(loaded[f'AUC_{name}'])
    s4b_rows.append(pop_row)

passing = [row for row in rule_rows if row['meets_rule']]
if len(passing) == 0:
    suggested_k = None
    suggestion_text = 'No retained marker count meets both rules.'
else:
    suggested_k = min([row['k'] for row in passing])
    suggestion_text = f'Suggested k = {suggested_k}'

notes = [
    'Results are from seed ' + seed_number(seed_dir) + ' of the del2MH panel (AFR_3 and AFR_5 removed), directory ' + os.path.basename(seed_dir.rstrip('/\\')) + '. Population labels and haplotype encoders were fit on the training set only.',
    'Sampled Min is the minimum observed among the evaluated subsets. When the sampling mode is random, it is not the minimum over all theoretical subsets.',
    f'Suggested k is the smallest retained marker count whose median Macro-F1 is at least {min_macro_f1:.4f} and whose median AUC is at least {min_pop_auc:.4f} for every superpopulation. Medians are compared after rounding to 4 decimal places.',
    suggestion_text,
]
for row in rule_rows:
    if suggested_k is not None and row['k'] == suggested_k - 1:
        notes.append(
            f'At k = {row["k"]}, median Macro-F1 = {row["macro_f1"]:.4f} and the lowest superpopulation median AUC is {row["lowest_pop"]} {row["lowest_auc"]:.4f}.'
        )

os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
writer = pd.ExcelWriter(output_path, engine='openpyxl')
pd.DataFrame(s4a_rows).to_excel(writer, sheet_name='S4A_Overall_Summary', index=False)
pd.DataFrame(s4b_rows).to_excel(writer, sheet_name='S4B_Superpopulation_AUC', index=False)
pd.DataFrame({'Note': notes}).to_excel(writer, sheet_name='Notes', index=False)
for sheet_name in ['S4A_Overall_Summary', 'S4B_Superpopulation_AUC', 'Notes']:
    sheet = writer.sheets[sheet_name]
    for column_cells in sheet.columns:
        width = 12
        for cell in column_cells:
            if cell.value is not None:
                width = max(width, min(len(str(cell.value)) + 2, 78))
        sheet.column_dimensions[column_cells[0].column_letter].width = width
writer.close()
print(f'Wrote {output_path}')
print(f'Seed {seed_number(seed_dir)}: marker count {n_markers}; rows {len(s4a_rows)}; {suggestion_text}')
