import argparse
import pandas as pd
import numpy as np
from sklearn import preprocessing
from sklearn.naive_bayes import CategoricalNB
from scipy.special import logsumexp

parser = argparse.ArgumentParser(description = 'Validation of MHs using test set')
parser.add_argument('--training-genotype-file', '-g', type=str, required=True,
                       help='Training set genotype file')
parser.add_argument('--test-genotype-file', '-t', type=str, required=True,
                       help='Test set genotype file')
parser.add_argument('--sample-info-file', '-s', type=str, required=True,
                       help='Sample information file')
parser.add_argument('--output-prefix', '-o', type=str, required=True,
                       help='Output filename prefix')
args = parser.parse_args()
training_genotype_file = args.training_genotype_file
test_genotype_file = args.test_genotype_file
sample_info_file = args.sample_info_file
output_prefix = args.output_prefix

def reshape_mh_genotype(genotype_file):
    genotype_df = pd.read_csv(genotype_file, sep='\t').iloc[:, 1:]
    genotype_long = pd.melt(genotype_df, id_vars = 'IID', var_name = 'Locus.Allele', value_name = 'Genotype')
    genotype_long[['Locus', 'Allele']] = genotype_long['Locus.Allele'].str.split('.', expand = True)
    del(genotype_long['Locus.Allele'])
    genotype_wide = genotype_long.pivot(index = ['IID', 'Allele'], columns = 'Locus', values = 'Genotype').reset_index().drop(columns = ['Allele'])
    return genotype_wide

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

# Read in sample information
sample_info_df = pd.read_csv(sample_info_file, sep='\t').iloc[:, 1:]
sample_info_df.columns = ['IID', 'population']

# Read in and reshape training / test genotypes
training_genotype_wide = reshape_mh_genotype(training_genotype_file)
training_genotype_wide_withInfo = pd.merge(training_genotype_wide, sample_info_df, on = 'IID', how = 'left')

test_genotype_wide = reshape_mh_genotype(test_genotype_file)
mh_cols = [c for c in training_genotype_wide.columns if c != 'IID']
test_genotype_wide = test_genotype_wide[['IID'] + mh_cols]
test_genotype_wide_withInfo = pd.merge(test_genotype_wide, sample_info_df, on = 'IID', how = 'left')
IID_test = list(test_genotype_wide_withInfo['IID'])[::2]
populationTrueTest = list(test_genotype_wide_withInfo['population'])[::2]

# Population labels: fit on training only
popEncoder = preprocessing.LabelEncoder()
popEncoder.fit(training_genotype_wide_withInfo['population'].drop_duplicates())
yTrainTwice = popEncoder.transform(training_genotype_wide_withInfo['population'])
class_names = list(popEncoder.classes_)

# Haplotypes: OrdinalEncoder fit on training only; unseen test alleles -> -1
train_raw = training_genotype_wide_withInfo[mh_cols].to_numpy(dtype = object)
test_raw = test_genotype_wide_withInfo[mh_cols].to_numpy(dtype = object)
trainX = np.empty(train_raw.shape, dtype = int)
testX_all = np.empty(test_raw.shape, dtype = int)
n_unknown = 0
for j in range(len(mh_cols)):
    enc = preprocessing.OrdinalEncoder(handle_unknown = 'use_encoded_value', unknown_value = -1)
    trainX[:, j] = enc.fit_transform(train_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    testX_all[:, j] = enc.transform(test_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    n_unknown += int(np.sum(testX_all[:, j] < 0))
print(f'Unseen haplotype allele codes in test set: {n_unknown}')

# Build model on training set
trainY = np.array(yTrainTwice)
CNB = CategoricalNB()
CNB.fit(trainX, trainY)

# Predict test set
probTable = np.zeros(shape=(len(populationTrueTest), len(class_names)))
for i in range(len(populationTrueTest)):
    testX = testX_all[2 * i: 2 * i + 2, ]
    jll = joint_log_likelihood(testX, CNB)
    log_prob_all = logsumexp(jll)
    normalizedLogProb = jll - log_prob_all
    # CNB.classes_ are label codes 0..K-1 matching popEncoder.classes_ order
    probTable[i, ] = np.exp(normalizedLogProb)
yPred = CNB.classes_[np.argmax(probTable, axis=1)]
populationPredTest = popEncoder.inverse_transform(yPred)

# Save predictions.tsv only (IID, yTrue, yPred, class probabilities)
pred_df = pd.DataFrame({'IID': IID_test, 'yTrue': populationTrueTest, 'yPred': list(populationPredTest)})
for j, cname in enumerate(class_names):
    pred_df[cname] = probTable[:, j]
predictions_tsv = f'{output_prefix}_predictions.tsv'
pred_df.to_csv(predictions_tsv, sep='\t', index=False)
print(f'Wrote {predictions_tsv}')
