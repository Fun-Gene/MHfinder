import argparse
import os
import sys
import time
from itertools import combinations
from math import comb
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from sklearn import preprocessing
from sklearn.naive_bayes import CategoricalNB

# Fit CategoricalNB once on the training set.
# Precompute the test-set log likelihood at each locus. A random subset only sums the retained loci; the model is not retrained.

parser = argparse.ArgumentParser(description='Random kept MHs on a fixed test set using one Naive Bayes model')
parser.add_argument('--mhs-genotype-file-train', '-g', type=str, required=True,
                    help='Training set MH genotype file')
parser.add_argument('--mhs-genotype-file-test', '-t', type=str, required=True,
                    help='Test set MH genotype file')
parser.add_argument('--sample-info-file', '-s', type=str, required=True,
                    help='Sample information file')
parser.add_argument('--random-seed', '-r', type=int, default=1234,
                    help='Random seed, restarted for every kept size (default: 1234)')
parser.add_argument('--times', type=int, default=10000,
                    help='Number of random subsets for each kept size (default: 10000)')
parser.add_argument('--output-dir', '-d', type=str, required=True,
                    help='Output directory')
args = parser.parse_args()
if args.times < 1:
    parser.error('--times must be >= 1')
training_genotype_file = args.mhs_genotype_file_train
test_genotype_file = args.mhs_genotype_file_test
sample_info_file = args.sample_info_file
random_seed = args.random_seed
sim_times = args.times
output_dir = args.output_dir.rstrip('/\\')
prob_atol = 1e-6

def reshape_mh_genotype(genotype_file):
    # Wide table (two A1/A2 columns per locus) to two rows per sample and one column per locus
    infile = open(genotype_file, 'r', encoding='utf-8')
    genotype_df = pd.read_csv(infile, sep='\t').iloc[:, 1:]
    infile.close()
    genotype_long = pd.melt(genotype_df, id_vars='IID', var_name='Locus.Allele', value_name='Genotype')
    genotype_long[['Locus', 'Allele']] = genotype_long['Locus.Allele'].str.split('.', expand=True)
    del genotype_long['Locus.Allele']
    genotype_wide = genotype_long.pivot(index=['IID', 'Allele'], columns='Locus', values='Genotype').reset_index().drop(columns=['Allele'])
    return genotype_wide

infile = open(sample_info_file, 'r', encoding='utf-8')
sample_info_df = pd.read_csv(infile, sep='\t').iloc[:, 1:]
infile.close()
sample_info_df.columns = ['IID', 'population']
if sample_info_df['IID'].duplicated().any():
    print('Sample info file has duplicated IID')
    sys.exit(1)

training_genotype_wide = reshape_mh_genotype(training_genotype_file)
if training_genotype_wide.shape[0] != 2 * training_genotype_wide['IID'].nunique():
    print('Each training sample needs exactly two allele rows (A1 and A2)')
    sys.exit(1)
training_genotype_wide_withInfo = pd.merge(training_genotype_wide, sample_info_df, on='IID', how='left')
if training_genotype_wide_withInfo['population'].isna().any():
    print('Some training samples have no population in the sample info file')
    sys.exit(1)

test_genotype_wide = reshape_mh_genotype(test_genotype_file)
if test_genotype_wide.shape[0] != 2 * test_genotype_wide['IID'].nunique():
    print('Each test sample needs exactly two allele rows (A1 and A2)')
    sys.exit(1)
mh_cols = [c for c in training_genotype_wide.columns if c != 'IID']
missing_loci = [c for c in mh_cols if c not in test_genotype_wide.columns]
if len(missing_loci) > 0:
    print('Test genotype file is missing loci: ' + ', '.join(missing_loci))
    sys.exit(1)
test_genotype_wide = test_genotype_wide[['IID'] + mh_cols]
test_genotype_wide_withInfo = pd.merge(test_genotype_wide, sample_info_df, on='IID', how='left')
if test_genotype_wide_withInfo['population'].isna().any():
    print('Some test samples have no population in the sample info file')
    sys.exit(1)
IID_test = [str(i) for i in list(test_genotype_wide_withInfo['IID'])[::2]]
populationTrueTest = list(test_genotype_wide_withInfo['population'])[::2]
train_ids = set(str(i) for i in training_genotype_wide['IID'])
test_ids = set(IID_test)
n_overlap = len(train_ids & test_ids)
if n_overlap > 0:
    print(f'Warning: {n_overlap} IIDs appear in both the training and test genotype files')

# Fit population labels and haplotype encodings on the training set only, so the test set does not leak into the model
popEncoder = preprocessing.LabelEncoder()
popEncoder.fit(training_genotype_wide_withInfo['population'].drop_duplicates())
yTrainTwice = popEncoder.transform(training_genotype_wide_withInfo['population'])
class_names = [str(c) for c in popEncoder.classes_]
n_class = len(class_names)
y_true_idx = popEncoder.transform(populationTrueTest).astype(int)

train_raw = training_genotype_wide_withInfo[mh_cols].to_numpy(dtype=object)
test_raw = test_genotype_wide_withInfo[mh_cols].to_numpy(dtype=object)
trainX = np.empty(train_raw.shape, dtype=int)
testX_all = np.empty(test_raw.shape, dtype=int)
n_unknown = 0
for j in range(len(mh_cols)):
    enc = preprocessing.OrdinalEncoder(handle_unknown='use_encoded_value', unknown_value=-1)
    trainX[:, j] = enc.fit_transform(train_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    testX_all[:, j] = enc.transform(test_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    n_unknown += int(np.sum(testX_all[:, j] < 0))
print(f'Unseen haplotype allele codes in test set: {n_unknown}')

CNB = CategoricalNB()
CNB.fit(trainX, np.array(yTrainTwice))
if list(CNB.classes_) != list(range(n_class)):
    print('Unexpected CategoricalNB class codes: ' + str(list(CNB.classes_)))
    sys.exit(1)
if CNB.n_features_in_ != len(mh_cols):
    print('Feature count after fitting does not match the number of loci')
    sys.exit(1)

n_sample = len(IID_test)
n_loci = len(mh_cols)
# L[i, j, c] is the sum of the two haplotype log likelihoods for test sample i, locus j and population c. Unknown haplotypes (code -1) are left out.
L = np.zeros((n_sample, n_loci, n_class), dtype=np.float64)
for j in range(n_loci):
    log_prob_j = np.asarray(CNB.feature_log_prob_[j], dtype=np.float64)
    n_cat = log_prob_j.shape[1]
    for row_offset in (0, 1):
        allele_codes = testX_all[row_offset::2, j].astype(int)
        valid = (allele_codes >= 0) & (allele_codes < n_cat)
        if np.any(valid):
            L[valid, j, :] += log_prob_j[:, allele_codes[valid]].T
log_prior = np.asarray(CNB.class_log_prior_, dtype=np.float64)

# With every locus retained, probabilities must match the existing test_predictions.tsv. Stop before random dropout if they do not.
ref_path = os.path.join(os.path.dirname(os.path.abspath(test_genotype_file)), 'test_predictions.tsv')
if not os.path.isfile(ref_path):
    print('Cannot find full-marker predictions for the check: ' + ref_path)
    sys.exit(1)
ref_file = open(ref_path, 'r', encoding='utf-8')
ref_df = pd.read_csv(ref_file, sep='\t')
ref_file.close()
ref_df['IID'] = ref_df['IID'].astype(str)
if ref_df['IID'].duplicated().any() or len(ref_df) != n_sample or set(ref_df['IID']) != set(IID_test):
    print('test_predictions.tsv should contain exactly one row for each test sample')
    sys.exit(1)
ref_df = ref_df.set_index('IID').loc[IID_test].reset_index()
missing_cols = [c for c in ['yTrue', 'yPred'] + class_names if c not in ref_df.columns]
if len(missing_cols) > 0:
    print('test_predictions.tsv is missing columns: ' + ', '.join(missing_cols))
    sys.exit(1)
if not np.array_equal(ref_df['yTrue'].astype(str).to_numpy(), np.array(populationTrueTest, dtype=str)):
    print('yTrue in test_predictions.tsv does not match the test sample populations')
    sys.exit(1)

jll_full = L.sum(axis=1) + log_prior
prob_full = np.exp(jll_full - logsumexp(jll_full, axis=1, keepdims=True))
yhat_full = np.argmax(jll_full, axis=1)
ref_prob = ref_df[class_names].to_numpy(dtype=float)
max_abs = float(np.max(np.abs(ref_prob - prob_full)))
our_pred_names = np.array(class_names)[yhat_full]
n_pred_mismatch = int(np.sum(our_pred_names != ref_df['yPred'].astype(str).to_numpy()))
print(f'Full-marker probability max abs diff vs {ref_path}: {max_abs}')
print(f'Full-marker yPred mismatches: {n_pred_mismatch}')
if (not np.isfinite(max_abs)) or max_abs > prob_atol or n_pred_mismatch > 0:
    print(f'Full-marker check failed (max abs diff {max_abs}, yPred mismatches {n_pred_mismatch}). Random dropout was not started.')
    sys.exit(1)
print('Full-marker check passed')

supports = np.array([(y_true_idx == c).sum() for c in range(n_class)], dtype=np.float64)
weights = supports / supports.sum()
pos_index = []
neg_index = []
for c in range(n_class):
    pos_index.append(np.where(y_true_idx == c)[0])
    neg_index.append(np.where(y_true_idx != c)[0])
metric_names = (
    ['ACC', 'Macro_AUC', 'Weighted_AUC']
    + [f'AUC_{name}' for name in class_names]
    + ['Macro_F1', 'Weighted_F1']
    + [f'F1_{name}' for name in class_names]
)

print(f'{n_sample} test samples, {n_loci} loci, {n_class} classes, up to {sim_times} subsets per kept size')
run_t0 = time.perf_counter()
for k in range(n_loci - 1, 0, -1):
    k_t0 = time.perf_counter()
    # Restart the same seed for every retained size, so rerunning one k alone does not change its subsets
    n_all = comb(n_loci, k)
    if n_all <= sim_times:
        idx = np.array(list(combinations(range(n_loci), k)), dtype=np.int32)
    else:
        rng = np.random.default_rng(random_seed)
        seen = set()
        rows = []
        while len(rows) < sim_times:
            pick = tuple(np.sort(rng.choice(n_loci, size=k, replace=False)))
            if pick not in seen:
                seen.add(pick)
                rows.append(pick)
        idx = np.array(rows, dtype=np.int32)
    n_sim = idx.shape[0]
    print(f'kept {k}: {n_sim} subsets')

    # jll[:, s, :] = L[:, idx[s], :].sum(axis=1) + log_prior
    jll = np.zeros((n_sample, n_sim, n_class), dtype=np.float64)
    for t in range(k):
        jll += L[:, idx[:, t], :]
    jll += log_prior
    prob = np.exp(jll - logsumexp(jll, axis=2, keepdims=True))
    y_pred = np.argmax(jll, axis=2).astype(np.uint8)

    acc = (y_pred == y_true_idx[:, None]).mean(axis=0)
    f1 = np.zeros((n_sim, n_class), dtype=np.float64)
    for c in range(n_class):
        true_c = y_true_idx == c
        pred_c = y_pred == c
        tp = (pred_c & true_c[:, None]).sum(axis=0)
        fp = (pred_c & ~true_c[:, None]).sum(axis=0)
        fn = (~pred_c & true_c[:, None]).sum(axis=0)
        denom = (2 * tp + fp + fn).astype(np.float64)
        good = denom > 0
        f1[good, c] = (2.0 * tp[good]) / denom[good]

    # Compare scores pairwise: 1 when the positive sample ranks higher, 0.5 when tied. This matches the tie handling in roc_auc_score.
    scores = np.transpose(prob, (1, 0, 2))
    auc = np.empty((n_sim, n_class), dtype=np.float64)
    auc_batch = 2000
    for c in range(n_class):
        pos = pos_index[c]
        neg = neg_index[c]
        n_pos = len(pos)
        n_neg = len(neg)
        if n_pos == 0 or n_neg == 0:
            auc[:, c] = np.nan
            continue
        pair_count = float(n_pos * n_neg)
        sc = scores[:, :, c]
        for s in range(0, n_sim, auc_batch):
            sp = sc[s:s + auc_batch][:, pos]
            sn = sc[s:s + auc_batch][:, neg]
            gt = np.sum(sp[:, :, None] > sn[:, None, :], axis=(1, 2), dtype=np.float64)
            eq = np.sum(sp[:, :, None] == sn[:, None, :], axis=(1, 2), dtype=np.float64)
            auc[s:s + auc_batch, c] = (gt + 0.5 * eq) / pair_count

    macro_auc = np.nanmean(auc, axis=1)
    weighted_auc = np.nansum(auc * weights, axis=1)
    macro_f1 = np.nanmean(f1, axis=1)
    weighted_f1 = np.nansum(f1 * weights, axis=1)
    table = np.hstack([
        acc.reshape(-1, 1),
        macro_auc.reshape(-1, 1),
        weighted_auc.reshape(-1, 1),
        auc,
        macro_f1.reshape(-1, 1),
        weighted_f1.reshape(-1, 1),
        f1,
    ])

    kept_dir = os.path.join(output_dir, f'kept_{k}')
    os.makedirs(kept_dir, exist_ok=True)
    metrics_path = os.path.join(kept_dir, 'metrics.tsv')
    metrics_file = open(metrics_path, 'w', encoding='utf-8')
    metrics_file.write('\t'.join(metric_names) + '\n')
    for r in range(n_sim):
        pieces = []
        for value in table[r]:
            if np.isnan(value):
                pieces.append('nan')
            else:
                pieces.append(f'{value:.10f}')
        metrics_file.write('\t'.join(pieces) + '\n')
    metrics_file.close()

    kept = np.zeros((n_sim, n_loci), dtype=np.uint8)
    kept[np.arange(n_sim)[:, None], idx] = 1
    pred_path = os.path.join(kept_dir, 'predictions.npz')
    np.savez(
        pred_path,
        prob=np.transpose(prob, (1, 0, 2)).astype(np.float32),
        y_pred=np.transpose(y_pred),
        y_true=y_true_idx.astype(np.uint8),
        kept=kept,
        iid=np.array(IID_test),
        classes=np.array(class_names),
        markers=np.array(mh_cols),
    )
    print(f'kept {k} finished in {time.perf_counter() - k_t0:.1f} s, wrote {kept_dir}')

print(f'All kept sizes finished in {time.perf_counter() - run_t0:.1f} s')
