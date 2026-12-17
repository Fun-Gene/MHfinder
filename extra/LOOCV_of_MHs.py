import argparse
import pandas as pd
import numpy as np
from sklearn import preprocessing
from sklearn.naive_bayes import CategoricalNB
from scipy.special import logsumexp

parser = argparse.ArgumentParser(description = 'Leave-one-out cross-validation of MHs')
parser.add_argument('--mhs-genotype-file', '-g', type=str, required=True,
                       help='MHs genotype file')
parser.add_argument('--sample-info-file', '-s', type=str, required=True,
                       help='Sample information file')
parser.add_argument('--output-prefix', '-o', type=str, required=True,
                       help='Output filename prefix')
args = parser.parse_args()
mhs_genotype_file = args.mhs_genotype_file
sample_info_file = args.sample_info_file
output_prefix = args.output_prefix

def joint_log_likelihood(X, CNB):
    # Unknown haplotypes encoded as -1 are skipped (no likelihood contribution)
    jll = np.zeros(CNB.class_count_.shape[0])
    for j in range(CNB.n_features_in_):
        n_cat = CNB.feature_log_prob_[j].shape[1]
        indice1 = int(X[0, j])
        indice2 = int(X[1, j])
        if 0 <= indice1 < n_cat:
            jll += CNB.feature_log_prob_[j][:, indice1]
        if 0 <= indice2 < n_cat:
            jll += CNB.feature_log_prob_[j][:, indice2]
    total_ll = jll + CNB.class_log_prior_
    return total_ll

def encode_train_test(train_raw, test_raw):
    # Fit OrdinalEncoder on train only; unseen test alleles -> -1
    train_num = np.empty(train_raw.shape, dtype = int)
    test_num = np.empty(test_raw.shape, dtype = int)
    for j in range(train_raw.shape[1]):
        enc = preprocessing.OrdinalEncoder(handle_unknown = 'use_encoded_value', unknown_value = -1)
        train_num[:, j] = enc.fit_transform(train_raw[:, j].reshape(-1, 1)).ravel().astype(int)
        test_num[:, j] = enc.transform(test_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    return train_num, test_num

# Reshape MH-genotype dataframe
MHs_genotype_df = pd.read_csv(mhs_genotype_file, sep='\t').iloc[:, 1:]
MHs_genotype_long = pd.melt(MHs_genotype_df, id_vars = 'IID', var_name = 'Locus.Allele', value_name = 'Genotype')
MHs_genotype_long[['Locus', 'Allele']] = MHs_genotype_long['Locus.Allele'].str.split('.', expand = True)
del(MHs_genotype_long['Locus.Allele'])
MHs_genotype_wide = MHs_genotype_long.pivot(index = ['IID', 'Allele'], columns = 'Locus', values = 'Genotype').reset_index().drop(columns = ['Allele'])

# Add sample information
sample_info_df = pd.read_csv(sample_info_file, sep='\t').iloc[:, 1:]
sample_info_df.columns = ['IID', 'population']
MHs_genotype_wide_withInfo = pd.merge(MHs_genotype_wide, sample_info_df, on = 'IID', how = 'left')

mh_cols = [c for c in MHs_genotype_wide.columns if c != 'IID']
geno_raw = MHs_genotype_wide_withInfo[mh_cols].to_numpy(dtype = object)

# Prepare y for LOOCV
IID = list(MHs_genotype_wide_withInfo['IID'])[::2]
populationTrue = list(MHs_genotype_wide_withInfo['population'])[::2]
popEncoder = preprocessing.LabelEncoder()
popEncoder.fit(MHs_genotype_wide_withInfo['population'].drop_duplicates())
yTwice = popEncoder.transform(MHs_genotype_wide_withInfo['population'])
class_names = list(popEncoder.classes_)

# Build model and predict: encode inside each LOO fold (train-only fit)
probTable = np.zeros(shape=(len(populationTrue), len(class_names)))
n_unknown_total = 0
for i in range(len(populationTrue)):
    train_raw = np.delete(geno_raw, [2 * i, 2 * i + 1], axis=0)
    test_raw = geno_raw[2 * i: 2 * i + 2, ]
    trainX, testX = encode_train_test(train_raw, test_raw)
    n_unknown_total += int(np.sum(testX < 0))
    trainY = np.concatenate([yTwice[:2 * i], yTwice[2 * i + 2:]])
    trainY = np.array(trainY)
    CNB = CategoricalNB()
    CNB.fit(trainX, trainY)
    jll = joint_log_likelihood(testX, CNB)
    log_prob_all = logsumexp(jll)
    normalizedLogProb = jll - log_prob_all
    probTable[i, ] = np.exp(normalizedLogProb)
print(f'Unseen haplotype allele codes across LOO test folds: {n_unknown_total}')
yPred = CNB.classes_[np.argmax(probTable, axis=1)]
populationPred = popEncoder.inverse_transform(yPred)

# Save predictions.tsv only (IID, yTrue, yPred, class probabilities)
pred_df = pd.DataFrame({'IID': IID, 'yTrue': populationTrue, 'yPred': populationPred})
for j, cname in enumerate(class_names):
    pred_df[cname] = probTable[:, j]
predictions_tsv = f'{output_prefix}_predictions.tsv'
pred_df.to_csv(predictions_tsv, sep='\t', index=False)
print(f'Wrote {predictions_tsv}')
