import argparse
import os
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn import metrics


def exact_binom_ci(k, n, alpha=0.05):
    """Clopper-Pearson exact binomial CI."""
    if n == 0:
        return (np.nan, np.nan)
    res = binomtest(int(k), int(n)).proportion_ci(
        confidence_level=1.0 - alpha, method="exact"
    )
    return (float(res.low), float(res.high))


def compute_all_metrics(y_true, y_pred, prob_table, classes):
    """
    Per-class TP/TN/FP/FN, AUC, Sensitivity, Specificity, PPV, NPV, F1;
    overall Accuracy; Macro and class-weighted summaries.
    y_true / y_pred / classes must use the same label type (e.g. all population names).
    """
    y_true = np.asarray(y_true)
    y_pred = np.asarray(y_pred)
    prob_table = np.asarray(prob_table, dtype=float)

    per_class = {}
    supports = []

    for i, c in enumerate(classes):
        t_bin = (y_true == c).astype(int)
        p_bin = (y_pred == c).astype(int)

        tp = int(((t_bin == 1) & (p_bin == 1)).sum())
        fn = int(((t_bin == 1) & (p_bin == 0)).sum())
        tn = int(((t_bin == 0) & (p_bin == 0)).sum())
        fp = int(((t_bin == 0) & (p_bin == 1)).sum())
        supports.append(tp + fn)

        auc = (
            metrics.roc_auc_score(t_bin, prob_table[:, i])
            if (0 < t_bin.sum() < len(t_bin))
            else np.nan
        )
        sens = tp / (tp + fn) if (tp + fn) > 0 else np.nan
        spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
        ppv = tp / (tp + fp) if (tp + fp) > 0 else np.nan
        npv = tn / (tn + fn) if (tn + fn) > 0 else np.nan
        f1 = metrics.f1_score(t_bin, p_bin, zero_division=0)

        per_class[c] = {
            "n_pos": tp + fn,
            "n_neg": tn + fp,
            "tp": tp,
            "tn": tn,
            "fp": fp,
            "fn": fn,
            "AUC": auc,
            "Sensitivity": sens,
            "Specificity": spec,
            "PPV": ppv,
            "NPV": npv,
            "F1": f1,
        }

    weights = np.array(supports, dtype=float) / sum(supports)
    summary = {"Accuracy": metrics.accuracy_score(y_true, y_pred)}

    for m in ["AUC", "Sensitivity", "Specificity", "PPV", "NPV", "F1"]:
        vals = np.array([per_class[c][m] for c in classes], dtype=float)
        summary[f"Macro_{m}"] = float(np.nanmean(vals))
        summary[f"Weighted_{m}"] = float(np.nansum(vals * weights))

    return per_class, summary


def stratified_bootstrap_ci(
    y_true, y_pred, prob_table, classes, n_boot=2000, seed=1234, alpha=0.05
):
    """Stratified bootstrap 95% CI for AUC/F1 and Macro/Weighted summaries."""
    rng = np.random.default_rng(seed)
    y_true = np.asarray(y_true)
    y_pred = np.asarray(y_pred)
    prob_table = np.asarray(prob_table, dtype=float)

    class_indices = {c: np.where(y_true == c)[0] for c in classes}
    lo_q = 100.0 * (alpha / 2.0)
    hi_q = 100.0 * (1.0 - alpha / 2.0)

    boot_summary = []
    boot_class = {c: [] for c in classes}

    for _ in range(n_boot):
        idx = np.concatenate([
            rng.choice(class_indices[c], size=len(class_indices[c]), replace=True)
            for c in classes
            if len(class_indices[c]) > 0
        ])
        pc, sm = compute_all_metrics(
            y_true[idx], y_pred[idx], prob_table[idx], classes
        )
        boot_summary.append(sm)
        for c in classes:
            boot_class[c].append(pc[c])

    summary_df = pd.DataFrame(boot_summary)
    summary_ci = {
        col: (
            float(np.nanpercentile(summary_df[col], lo_q)),
            float(np.nanpercentile(summary_df[col], hi_q)),
        )
        for col in summary_df.columns
    }

    class_ci = {}
    for c in classes:
        cdf = pd.DataFrame(boot_class[c])
        class_ci[c] = {
            m: (
                float(np.nanpercentile(cdf[m], lo_q)),
                float(np.nanpercentile(cdf[m], hi_q)),
            )
            for m in ["AUC", "F1", "Sensitivity", "Specificity", "PPV", "NPV"]
        }

    return class_ci, summary_ci


def format_evaluation_report(y_true, y_pred, prob_table, classes, n_boot=2000, seed=1234):
    """Paper-ready table strings (4 decimals) + overall accuracy string."""
    per_class, summary = compute_all_metrics(y_true, y_pred, prob_table, classes)
    class_boot_ci, summary_boot_ci = stratified_bootstrap_ci(
        y_true, y_pred, prob_table, classes, n_boot=n_boot, seed=seed
    )

    rows = []
    for c in classes:
        d = per_class[c]
        sens_ci = exact_binom_ci(d["tp"], d["tp"] + d["fn"])
        spec_ci = exact_binom_ci(d["tn"], d["tn"] + d["fp"])
        ppv_ci = exact_binom_ci(d["tp"], d["tp"] + d["fp"])
        npv_ci = exact_binom_ci(d["tn"], d["tn"] + d["fn"])
        auc_ci = class_boot_ci[c]["AUC"]
        f1_ci = class_boot_ci[c]["F1"]

        rows.append({
            "Group": f"{c} (n={d['n_pos']})",
            "AUC (95% CI)": f"{d['AUC']:.4f} ({auc_ci[0]:.4f}-{auc_ci[1]:.4f})",
            "Sensitivity (k/n; 95% CI)": f"{d['Sensitivity']:.4f} ({d['tp']}/{d['tp']+d['fn']}; {sens_ci[0]:.4f}-{sens_ci[1]:.4f})",
            "Specificity (k/n; 95% CI)": f"{d['Specificity']:.4f} ({d['tn']}/{d['tn']+d['fp']}; {spec_ci[0]:.4f}-{spec_ci[1]:.4f})",
            "PPV (k/n; 95% CI)": f"{d['PPV']:.4f} ({d['tp']}/{d['tp']+d['fp']}; {ppv_ci[0]:.4f}-{ppv_ci[1]:.4f})",
            "NPV (k/n; 95% CI)": f"{d['NPV']:.4f} ({d['tn']}/{d['tn']+d['fn']}; {npv_ci[0]:.4f}-{npv_ci[1]:.4f})",
            "F1 (95% CI)": f"{d['F1']:.4f} ({f1_ci[0]:.4f}-{f1_ci[1]:.4f})",
        })

    for prefix, label in [("Macro", "Macro-averaged"), ("Weighted", "Class-weighted")]:
        row = {"Group": label}
        for col_name, metric_key in [
            ("AUC (95% CI)", "AUC"),
            ("Sensitivity (k/n; 95% CI)", "Sensitivity"),
            ("Specificity (k/n; 95% CI)", "Specificity"),
            ("PPV (k/n; 95% CI)", "PPV"),
            ("NPV (k/n; 95% CI)", "NPV"),
            ("F1 (95% CI)", "F1"),
        ]:
            key = f"{prefix}_{metric_key}"
            val = summary[key]
            lo, hi = summary_boot_ci[key]
            row[col_name] = f"{val:.4f} ({lo:.4f}-{hi:.4f})"
        rows.append(row)

    n_total = len(y_true)
    n_correct = int((np.asarray(y_true) == np.asarray(y_pred)).sum())
    acc_ci = exact_binom_ci(n_correct, n_total)
    acc_str = f"{summary['Accuracy']:.4f} ({n_correct}/{n_total}; 95% CI: {acc_ci[0]:.4f}-{acc_ci[1]:.4f})"

    return pd.DataFrame(rows), acc_str


def load_predictions_tsv(predictions_tsv):
    """
    Read *_predictions.tsv with columns:
    IID, yTrue, yPred, <class1>, <class2>, ...
    Class probability columns follow yPred; order defines class order.
    """
    df = pd.read_csv(predictions_tsv, sep='\t', dtype=str)
    required = ['IID', 'yTrue', 'yPred']
    for col in required:
        if col not in df.columns:
            raise ValueError(f'Missing column {col} in {predictions_tsv}')
    classes = [c for c in df.columns if c not in required]
    if len(classes) == 0:
        raise ValueError(f'No class probability columns found in {predictions_tsv}')
    y_true = df['yTrue'].to_numpy()
    y_pred = df['yPred'].to_numpy()
    prob_table = df[classes].astype(float).to_numpy()
    return y_true, y_pred, prob_table, classes, df


def draw_confusion_matrix(predictions_tsv, output_prefix):
    """Call Draw_confusion_matrix.r on predictions.tsv; no temporary yTrue/yPred files."""
    rscript = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        'rscript',
        'Draw_confusion_matrix.r',
    )
    output_tiff = f'{output_prefix}_confusion_matrix.tiff'
    cmd = f'Rscript "{rscript}" -p "{predictions_tsv}" -o "{output_tiff}"'
    ret = os.system(cmd)
    if ret != 0:
        raise RuntimeError(f'Rscript failed while drawing confusion matrix: {cmd}')
    print(f'Wrote {output_tiff}')
    return output_tiff


def write_metrics_from_predictions(predictions_tsv, output_prefix, n_boot=2000, seed=1234):
    """Load predictions.tsv; write metrics_with_CI.xlsx, accuracy.txt, and confusion matrix."""
    y_true, y_pred, prob_table, classes, _ = load_predictions_tsv(predictions_tsv)
    report_df, acc_str = format_evaluation_report(
        y_true, y_pred, prob_table, classes, n_boot=n_boot, seed=seed
    )
    report_df.to_excel(f'{output_prefix}_metrics_with_CI.xlsx', index=False)
    acc_file = open(f'{output_prefix}_accuracy.txt', 'w')
    acc_file.write(acc_str + '\n')
    acc_file.close()
    print(f'Overall accuracy: {acc_str}')
    print(f'Wrote {output_prefix}_metrics_with_CI.xlsx')
    draw_confusion_matrix(predictions_tsv, output_prefix)
    return report_df, acc_str


parser = argparse.ArgumentParser(
    description='Compute class-specific metrics with CIs and draw a confusion matrix from predictions.tsv'
)
parser.add_argument('--predictions', '-p', type=str, required=True,
                    help='Path to *_predictions.tsv (IID, yTrue, yPred, class probs)')
parser.add_argument('--output-prefix', '-o', type=str, required=True,
                    help='Output filename prefix')
parser.add_argument('--n-boot', type=int, default=2000,
                    help='Stratified bootstrap replicates (default: 2000)')
parser.add_argument('--seed', type=int, default=1234,
                    help='Bootstrap random seed (default: 1234)')
args = parser.parse_args()
write_metrics_from_predictions(
    args.predictions, args.output_prefix, n_boot=args.n_boot, seed=args.seed
)
