# fold_k _test keeps samples with Fold == k. _train keeps the other four folds.
# sample_info population is super_pop. Row order follows the original fam.

import os
import subprocess

base_dir = os.path.dirname(os.path.abspath(__file__))
fold_file = os.path.normpath(os.path.join(
    base_dir, "..", "01_assign_5fold",
    "integrated_call_samples_v3.20130502.ALL.with_fold.tsv"))
plink_prefix = os.path.normpath(os.path.join(
    base_dir, "..", "02_preprocess_1kgp3",
    "all_phase3_autosome_snv_clean_plink1"))
stem = "all_phase3_autosome_snv_clean_plink1"

fold_of = {}
super_pop_of = {}
infile = open(fold_file, "r", encoding="utf-8")
header = infile.readline().rstrip("\r\n").split("\t")
idx_sample = header.index("sample")
idx_super = header.index("super_pop")
idx_fold = header.index("Fold")
for line in infile:
    parts = line.rstrip("\r\n").split("\t")
    fold_of[parts[idx_sample]] = int(parts[idx_fold])
    super_pop_of[parts[idx_sample]] = parts[idx_super]
infile.close()

fam_rows = []
infile = open(plink_prefix + ".fam", "r", encoding="utf-8")
for line in infile:
    parts = line.split()
    fam_rows.append((parts[0], parts[1]))
infile.close()

all_info = open(os.path.join(base_dir, "sample_Info.tsv"), "w", encoding="utf-8", newline="\n")
all_info.write("FID\tIID\tpopulation\n")
for fid, iid in fam_rows:
    all_info.write(fid + "\t" + iid + "\t" + super_pop_of[iid] + "\n")
all_info.close()

for fold_id in [1, 2, 3, 4, 5]:
    folder = os.path.join(base_dir, "fold_" + str(fold_id))
    os.makedirs(folder, exist_ok=True)
    keep_train = open(os.path.join(folder, "keep_train.txt"), "w", encoding="utf-8", newline="\n")
    keep_test = open(os.path.join(folder, "keep_test.txt"), "w", encoding="utf-8", newline="\n")
    info_train = open(os.path.join(folder, "sample_info_train.tsv"), "w", encoding="utf-8", newline="\n")
    info_test = open(os.path.join(folder, "sample_info_test.tsv"), "w", encoding="utf-8", newline="\n")
    info_train.write("FID\tIID\tpopulation\n")
    info_test.write("FID\tIID\tpopulation\n")
    for fid, iid in fam_rows:
        if fold_of[iid] == fold_id:
            keep_test.write(fid + " " + iid + "\n")
            info_test.write(fid + "\t" + iid + "\t" + super_pop_of[iid] + "\n")
        else:
            keep_train.write(fid + " " + iid + "\n")
            info_train.write(fid + "\t" + iid + "\t" + super_pop_of[iid] + "\n")
    keep_train.close()
    keep_test.close()
    info_train.close()
    info_test.close()
    for role in ["train", "test"]:
        out_prefix = os.path.join(folder, stem + "_" + role)
        # plink2 will not replace an existing output file.
        for ext in [".bed", ".bim", ".fam", ".log"]:
            old_path = out_prefix + ext
            if os.path.exists(old_path):
                os.remove(old_path)
        print("fold_" + str(fold_id) + " " + role, flush=True)
        subprocess.run([
            "plink2",
            "--bfile", plink_prefix,
            "--keep", os.path.join(folder, "keep_" + role + ".txt"),
            "--make-bed",
            "--out", out_prefix,
        ], check=True)
