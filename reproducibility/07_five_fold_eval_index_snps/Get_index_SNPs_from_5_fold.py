# Every 3 lines, line 2 starts with the index SNP, marked by a leading "*".

import os

base_dir = os.path.dirname(os.path.abspath(__file__))
mh_root = os.path.normpath(os.path.join(base_dir, "..", "05_five_fold_scgwas"))

for fold_id in [1, 2, 3, 4, 5]:
    folder = os.path.join(base_dir, "fold_" + str(fold_id))
    os.makedirs(folder, exist_ok=True)
    mhs_file = os.path.join(mh_root, "fold_" + str(fold_id), "03_selected_MHs.txt")
    outfile = open(os.path.join(folder, "index_SNPs.snplist"), "w", encoding="utf-8", newline="\n")
    infile = open(mhs_file, "r", encoding="utf-8")
    i = 1
    n = 0
    for line in infile:
        if i % 3 == 2:
            index_snp = line.strip().split("\t")[0].replace("*", "")
            outfile.write(index_snp + "\n")
            n += 1
        i += 1
    infile.close()
    outfile.close()
    print("fold_" + str(fold_id) + ": " + str(n))
