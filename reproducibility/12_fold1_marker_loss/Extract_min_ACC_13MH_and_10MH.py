import argparse
import os
import numpy as np
import pandas as pd

# Extract the subset with the lowest overall accuracy from kept_13 and kept_10.
# Ties in overall accuracy are broken by the lowest Macro-F1; outputs predictions and retained marker names.

parser = argparse.ArgumentParser(description='Extract the lowest-accuracy subset for kept_13 and kept_10')
parser.add_argument('--kept-dir', type=str, default='random_kept_test_seed_1234',
                    help='Directory containing kept_13 and kept_10 (default: random_kept_test_seed_1234)')
parser.add_argument('--output-dir', type=str, default='min_ACC_13_and_10',
                    help='Directory for the extracted predictions and marker lists')
args = parser.parse_args()
kept_dir = args.kept_dir.rstrip('/\\')
output_dir = args.output_dir.rstrip('/\\')
os.makedirs(output_dir, exist_ok=True)

for k in [13, 10]:
    metrics_path = os.path.join(kept_dir, 'kept_{0}'.format(k), 'metrics.tsv')
    infile = open(metrics_path, 'r', encoding='utf-8')
    metrics = pd.read_csv(infile, sep='\t')
    infile.close()
    if 'ACC' not in metrics.columns or 'Macro_F1' not in metrics.columns:
        print(metrics_path + ' needs ACC and Macro_F1 columns')
        raise SystemExit(1)
    acc = metrics['ACC'].to_numpy(dtype=float)
    macro_f1 = metrics['Macro_F1'].to_numpy(dtype=float)
    min_acc = float(np.min(acc))
    acc_indices = np.flatnonzero(acc == min_acc)
    min_f1 = float(np.min(macro_f1[acc_indices]))
    chosen = np.flatnonzero((acc == min_acc) & (macro_f1 == min_f1))
    sim = int(chosen[0])
    if len(acc_indices) == 1:
        print('kept_{0}: minimum ACC = {1:.10f}, simulation {2}'.format(k, min_acc, sim))
    else:
        print('kept_{0}: minimum ACC = {1:.10f} is shared by {2} simulations; lowest Macro-F1 = {3:.10f}, simulation {4}'.format(
            k, min_acc, len(acc_indices), min_f1, sim
        ))
    if len(chosen) > 1:
        print('kept_{0}: Macro-F1 is also tied at simulations {1}; using the first'.format(
            k, ', '.join([str(int(i)) for i in chosen])
        ))

    store = np.load(os.path.join(kept_dir, 'kept_{0}'.format(k), 'predictions.npz'))
    classes = [str(name) for name in store['classes']]
    markers = [str(name) for name in store['markers']]
    iid = [str(name) for name in store['iid']]
    y_true = store['y_true']
    y_pred = store['y_pred'][sim]
    prob = store['prob'][sim]
    kept = store['kept'][sim]
    pred_table = pd.DataFrame({
        'IID': iid,
        'yTrue': [classes[int(code)] for code in y_true],
        'yPred': [classes[int(code)] for code in y_pred],
    })
    for class_index, class_name in enumerate(classes):
        pred_table[class_name] = prob[:, class_index]
    marker_names = [markers[j] for j in range(len(markers)) if int(kept[j]) == 1]
    pred_path = os.path.join(output_dir, 'kept_{0}_min_ACC_predictions.tsv'.format(k))
    pred_table.to_csv(pred_path, sep='\t', index=False)
    marker_path = os.path.join(output_dir, 'kept_{0}_min_ACC_markers.txt'.format(k))
    outfile = open(marker_path, 'w', encoding='utf-8')
    for name in marker_names:
        outfile.write(name + '\n')
    outfile.close()
    print('kept_{0} simulation {1}: {2} markers, wrote {3}'.format(k, sim, len(marker_names), pred_path))
    store.close()
