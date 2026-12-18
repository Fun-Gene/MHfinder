# Index SNP dosage is 0, 1, or 2, one row per sample.
# If the counted allele differs from the training file, dosage is set to 2 - dosage.

import os
import numpy as np
import pandas as pd
from sklearn import preprocessing
from sklearn.naive_bayes import CategoricalNB

base_dir = os.path.dirname(os.path.abspath(__file__))
sample_info_file = os.path.normpath(os.path.join(base_dir, "..", "04_split_5fold_plink", "sample_Info.tsv"))

sample_info_df = pd.read_csv(sample_info_file, sep="\t").iloc[:, 1:]
sample_info_df.columns = ["IID", "population"]

for fold_id in [1, 2, 3, 4, 5]:
    folder = os.path.join(base_dir, "fold_" + str(fold_id))
    train_raw = pd.read_csv(os.path.join(folder, "index_SNPs_genotype_train.raw"), sep=r"\s+")
    test_raw = pd.read_csv(os.path.join(folder, "index_SNPs_genotype_test.raw"), sep=r"\s+")

    train_allele = {}
    train_col = {}
    for col in list(train_raw.columns)[6:]:
        rsid, allele = col.rsplit("_", 1)
        train_allele[rsid] = allele
        train_col[rsid] = col
    test_allele = {}
    test_col = {}
    for col in list(test_raw.columns)[6:]:
        rsid, allele = col.rsplit("_", 1)
        test_allele[rsid] = allele
        test_col[rsid] = col

    snp_ids = list(train_col.keys())
    trainX = np.empty((len(train_raw), len(snp_ids)), dtype=int)
    testX = np.empty((len(test_raw), len(snp_ids)), dtype=int)
    n_flipped = 0
    for j, rsid in enumerate(snp_ids):
        trainX[:, j] = train_raw[train_col[rsid]].to_numpy(dtype=int)
        dosage = test_raw[test_col[rsid]].to_numpy(dtype=int)
        if test_allele[rsid] != train_allele[rsid]:
            dosage = 2 - dosage
            n_flipped += 1
        testX[:, j] = dosage

    train_info = pd.merge(train_raw[["IID"]], sample_info_df, on="IID", how="left")
    test_info = pd.merge(test_raw[["IID"]], sample_info_df, on="IID", how="left")

    popEncoder = preprocessing.LabelEncoder()
    popEncoder.fit(train_info["population"].drop_duplicates())
    yTrain = popEncoder.transform(train_info["population"])
    class_names = list(popEncoder.classes_)

    CNB = CategoricalNB(min_categories=3)
    CNB.fit(trainX, yTrain)
    prob_by_code = CNB.predict_proba(testX)
    probTable = np.zeros((len(test_info), len(class_names)))
    for j, code in enumerate(CNB.classes_):
        probTable[:, int(code)] = prob_by_code[:, j]
    populationPred = popEncoder.inverse_transform(np.argmax(probTable, axis=1))

    pred_df = pd.DataFrame({
        "IID": list(test_info["IID"]),
        "yTrue": list(test_info["population"]),
        "yPred": list(populationPred),
    })
    for j, cname in enumerate(class_names):
        pred_df[cname] = probTable[:, j]
    predictions_tsv = os.path.join(folder, "test_predictions.tsv")
    pred_df.to_csv(predictions_tsv, sep="\t", index=False)
    print("fold_" + str(fold_id) + ": " + str(len(test_info)) + " samples, flipped alleles " + str(n_flipped))
    print(predictions_tsv)
