import argparse
import os
import re
import sys
import numpy as np
import pandas as pd

# Chen has 10 microhaplotypes and is compared with kept_10. Zhu has 13 and is compared with kept_13.
# Rank the 79-person metrics inside random_kept_79 and the 619-person metrics inside random_kept_619.
# Percentile = (count strictly below + 0.5 * count equal) / count of finite simulations. Confidence intervals are not used.

parser = argparse.ArgumentParser(description='Percentile of Chen and Zhu metrics inside random-kept results with the same marker count')
parser.add_argument('--chen-zhu-dir', type=str, default=os.path.join('..', '16_eval_698_chen_zhu'),
                    help='Folder with Chen/Zhu accuracy txt and metrics xlsx')
parser.add_argument('--random-kept-79', type=str, default='random_kept_79_seed_1234',
                    help='Random-kept directory for the 79-person test set')
parser.add_argument('--random-kept-619', type=str, default='random_kept_619_seed_1234',
                    help='Random-kept directory for the 619-person test set')
parser.add_argument('--output', type=str, default='Chen_Zhu_quantile_in_random_kept.xlsx',
                    help='Output workbook')
args = parser.parse_args()
chen_zhu_dir = args.chen_zhu_dir
output_path = args.output
panel_kept = {'Chen': 10, 'Zhu': 13}
test_dirs = {'79': args.random_kept_79, '619': args.random_kept_619}
metric_columns = [
    ('AUC (95% CI)', 'AUC'),
    ('Sensitivity (k/n; 95% CI)', 'Sensitivity'),
    ('Specificity (k/n; 95% CI)', 'Specificity'),
    ('PPV (k/n; 95% CI)', 'PPV'),
    ('NPV (k/n; 95% CI)', 'NPV'),
    ('F1 (95% CI)', 'F1'),
]
rate_metrics = ['Sensitivity', 'Specificity', 'PPV', 'NPV']
equal_atol = 5e-11

def point_estimate(text):
    # Use the exact correct/total fraction when the cell contains one. Otherwise use the number before the parenthesis and drop the confidence interval.
    text = str(text).strip()
    count_match = re.search(r'\((\d+)/(\d+)', text)
    if count_match is not None:
        denominator = int(count_match.group(2))
        if denominator == 0:
            print('Point estimate has a zero denominator: ' + text)
            sys.exit(1)
        return int(count_match.group(1)) / denominator
    value_match = re.match(r'\s*([0-9]*\.?[0-9]+)', text)
    if value_match is None:
        print('Cannot read a point estimate from: ' + text)
        sys.exit(1)
    return float(value_match.group(1))

def group_key(group):
    group = str(group)
    if group.startswith('Macro'):
        return 'Macro'
    if group.startswith('Class-weighted'):
        return 'Weighted'
    return group.split(' ')[0]

def percentile_rank(values, point):
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    n_sim = int(len(finite))
    if n_sim == 0 or not np.isfinite(point):
        return np.nan, n_sim, 0, 0, 0
    point_cmp = float(f'{point:.10f}')
    diff = finite - point_cmp
    n_equal = int(np.sum(np.abs(diff) <= equal_atol))
    n_below = int(np.sum(diff < -equal_atol))
    n_above = n_sim - n_below - n_equal
    percentile = (n_below + 0.5 * n_equal) / n_sim
    return float(percentile), n_sim, n_below, n_equal, n_above

rows = []
for panel in ['Chen', 'Zhu']:
    kept_k = panel_kept[panel]
    for test_name in ['79', '619']:
        seed_dir = test_dirs[test_name]
        accuracy_path = os.path.join(chen_zhu_dir, f'{panel}_{test_name}_accuracy.txt')
        metrics_path = os.path.join(chen_zhu_dir, f'{panel}_{test_name}_metrics_with_CI.xlsx')
        kept_metrics_path = os.path.join(seed_dir, f'kept_{kept_k}', 'metrics.tsv')
        pred_path = os.path.join(seed_dir, f'kept_{kept_k}', 'predictions.npz')
        print(f'{panel} {test_name}: kept_{kept_k} in {seed_dir}')
        for path in [accuracy_path, metrics_path, kept_metrics_path, pred_path]:
            if not os.path.isfile(path):
                print('Missing file: ' + path)
                sys.exit(1)

        infile = open(accuracy_path, 'r', encoding='utf-8')
        accuracy_text = infile.read().strip()
        infile.close()
        accuracy_point = point_estimate(accuracy_text)

        infile = open(metrics_path, 'rb')
        full_metrics = pd.read_excel(infile)
        infile.close()
        if 'Group' not in full_metrics.columns:
            print('Metrics workbook has no Group column: ' + metrics_path)
            sys.exit(1)

        infile = open(kept_metrics_path, 'r', encoding='utf-8')
        kept_table = pd.read_csv(infile, sep='\t')
        infile.close()
        dist = {}
        for column in kept_table.columns:
            dist[column] = kept_table[column].to_numpy(dtype=float)

        store = np.load(pred_path)
        y_pred = np.array(store['y_pred'])
        y_true = np.array(store['y_true'])
        class_names = [str(c) for c in store['classes']]
        store.close()
        if y_pred.shape[0] != len(kept_table) and y_pred.shape[1] == len(kept_table):
            y_pred = y_pred.T
        if y_pred.shape[0] != len(kept_table) or y_true.shape[0] != y_pred.shape[1]:
            print(f'Prediction shape {y_pred.shape} does not match {len(kept_table)} simulations')
            sys.exit(1)

        n_sim = y_pred.shape[0]
        n_class = len(class_names)
        rate_grid = {}
        for metric_name in rate_metrics:
            rate_grid[metric_name] = np.full((n_sim, n_class), np.nan)
        supports = np.empty(n_class, dtype=float)
        for c in range(n_class):
            true_c = y_true == c
            pred_c = y_pred == c
            tp = np.sum(pred_c & true_c, axis=1).astype(float)
            fn = np.sum((~pred_c) & true_c, axis=1).astype(float)
            tn = np.sum((~pred_c) & (~true_c), axis=1).astype(float)
            fp = np.sum(pred_c & (~true_c), axis=1).astype(float)
            supports[c] = float(np.sum(true_c))
            sens_den = tp + fn
            spec_den = tn + fp
            ppv_den = tp + fp
            npv_den = tn + fn
            rate_grid['Sensitivity'][:, c] = np.divide(tp, sens_den, out=np.full(n_sim, np.nan), where=sens_den > 0)
            rate_grid['Specificity'][:, c] = np.divide(tn, spec_den, out=np.full(n_sim, np.nan), where=spec_den > 0)
            rate_grid['PPV'][:, c] = np.divide(tp, ppv_den, out=np.full(n_sim, np.nan), where=ppv_den > 0)
            rate_grid['NPV'][:, c] = np.divide(tn, npv_den, out=np.full(n_sim, np.nan), where=npv_den > 0)
        if supports.sum() <= 0:
            print('No class support in ' + pred_path)
            sys.exit(1)
        weights = supports / supports.sum()
        for metric_name in rate_metrics:
            grid = rate_grid[metric_name]
            for c, name in enumerate(class_names):
                dist[f'{metric_name}_{name}'] = grid[:, c]
            dist[f'Macro_{metric_name}'] = np.nanmean(grid, axis=1)
            dist[f'Weighted_{metric_name}'] = np.nansum(grid * weights, axis=1)

        comparisons = [('Overall', 'Accuracy', accuracy_point, 'ACC')]
        for _, metric_row in full_metrics.iterrows():
            key = group_key(metric_row['Group'])
            for column_name, metric_name in metric_columns:
                if column_name not in full_metrics.columns:
                    print(metrics_path + ' is missing column: ' + column_name)
                    sys.exit(1)
                if key == 'Macro':
                    dist_name = f'Macro_{metric_name}'
                elif key == 'Weighted':
                    dist_name = f'Weighted_{metric_name}'
                else:
                    dist_name = f'{metric_name}_{key}'
                comparisons.append((str(metric_row['Group']), metric_name, point_estimate(metric_row[column_name]), dist_name))

        for group_name, metric_name, point, dist_name in comparisons:
            if dist_name not in dist:
                print('Random-kept results have no column ' + dist_name)
                sys.exit(1)
            percentile, n_used, n_below, n_equal, n_above = percentile_rank(dist[dist_name], point)
            rows.append({
                'Panel': panel,
                'Test_set': test_name,
                'Kept_k': kept_k,
                'Reference': os.path.basename(seed_dir.rstrip('/\\')),
                'Group': group_name,
                'Metric': metric_name,
                'Point': point,
                'Percentile': percentile,
                'N_sim': n_used,
                'N_below': n_below,
                'N_equal': n_equal,
                'N_above': n_above,
            })
            print(f'  {group_name} {metric_name}: point {point:.4f}, percentile {percentile:.4f}')

notes = [
    'Chen uses kept_10. Zhu uses kept_13. These are the marker counts of the two published panels.',
    'The 79-person metrics are ranked inside random_kept_79_seed_1234. The 619-person metrics are ranked inside random_kept_619_seed_1234.',
    'Confidence intervals are ignored. Accuracy, sensitivity, specificity, PPV and NPV use the printed correct/total fraction. AUC and F1 use the printed number before the parenthesis, which has 4 decimal places.',
    'Percentile = (count strictly below + 0.5 * count equal) / count of finite simulations. 0.5 means the middle of the random-kept distribution. Values are treated as equal when they match at 10 decimal places.',
    'Accuracy, AUC and F1 come from metrics.tsv. Sensitivity, specificity, PPV and NPV are computed from predictions.npz. A rate with a zero denominator is left out. Macro is the unweighted mean. Class-weighted uses the test-set class sizes and does not drop a class from the weight total when its rate is missing.',
]
os.makedirs(os.path.dirname(os.path.abspath(output_path)) or '.', exist_ok=True)
result = pd.DataFrame(rows)
writer = pd.ExcelWriter(output_path, engine='openpyxl')
result.to_excel(writer, sheet_name='Quantiles', index=False)
pd.DataFrame({'Note': notes}).to_excel(writer, sheet_name='Notes', index=False)
for sheet_name in ['Quantiles', 'Notes']:
    sheet = writer.sheets[sheet_name]
    for column_cells in sheet.columns:
        width = 12
        for cell in column_cells:
            if cell.value is not None:
                width = max(width, min(len(str(cell.value)) + 2, 78))
        sheet.column_dimensions[column_cells[0].column_letter].width = width
writer.close()
print(f'Wrote {output_path}, {len(rows)} rows')
