# -*- coding: utf-8 -*-
# Extract chr 1, 6, 15, 22 with PLINK 1.9. Outputs stay in the source folder as _chrN.

import os
import subprocess
import sys

base_dir = os.path.dirname(os.path.abspath(__file__))
in_dir = os.path.normpath(os.path.join(base_dir, "..", "02_preprocess_1kgp3"))
stem = "all_phase3_autosome_snv_clean_plink1"
in_prefix = os.path.join(in_dir, stem)
chromosomes = [1, 6, 15, 22]

for ext in [".bed", ".bim", ".fam"]:
    path = in_prefix + ext
    if not os.path.exists(path):
        sys.exit("missing input: " + path)

for chrom in chromosomes:
    out_prefix = os.path.join(in_dir, stem + "_chr" + str(chrom))
    for ext in [".bed", ".bim", ".fam", ".log", ".nosex"]:
        old_path = out_prefix + ext
        if os.path.exists(old_path):
            os.remove(old_path)
    print("chr" + str(chrom), flush=True)
    subprocess.run([
        "plink",
        "--bfile", in_prefix,
        "--chr", str(chrom),
        "--make-bed",
        "--out", out_prefix,
    ], check=True)
    print("wrote " + out_prefix, flush=True)

print("done", flush=True)
