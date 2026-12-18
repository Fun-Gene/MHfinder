import sys

import numpy as np
import pandas as pd
import sklearn
from sklearn.model_selection import StratifiedKFold

input_file = "integrated_call_samples_v3.20130502.ALL.panel"
output_file = "integrated_call_samples_v3.20130502.ALL.with_fold.tsv"
version_file = "environment.txt"

n_splits = 5
shuffle = True
random_state = 1234

df = pd.read_csv(input_file, sep="\t", usecols=["sample", "pop", "super_pop", "gender"], dtype=str)
splitter = StratifiedKFold(n_splits=n_splits, shuffle=shuffle, random_state=random_state)
fold = np.zeros(len(df), dtype=int)
for fold_index, (train_index, test_index) in enumerate(splitter.split(np.zeros(len(df)), df["pop"].to_numpy())):
    fold[test_index] = fold_index + 1
df["Fold"] = fold
df.to_csv(output_file, sep="\t", index=False, lineterminator="\n")

sample_info = pd.DataFrame({
    "FID": "0",
    "IID": df["sample"],
    "population": df["super_pop"],
})
sample_info.to_csv("sample_Info.tsv", sep="\t", index=False, lineterminator="\n")

version_lines = [
    "python=" + sys.version.split()[0],
    "python_version_string=" + sys.version.replace("\n", " "),
    "numpy=" + np.__version__,
    "pandas=" + pd.__version__,
    "scikit_learn=" + sklearn.__version__,
]
outfile = open(version_file, "w", encoding="utf-8", newline="\n")
outfile.write("\n".join(version_lines) + "\n")
outfile.close()

print(output_file)
print(version_file)
print(repr(splitter))
