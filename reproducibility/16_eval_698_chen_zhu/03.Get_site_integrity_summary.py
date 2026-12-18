# Build a site-integrity table for the Chen and Zhu panels.
# Source labels: 1KGP 30x high-coverage release, 1KGP 30x raw VCF, or not in 1KGP 30x.

import os
import pandas as pd

base_dir = os.path.dirname(os.path.abspath(__file__))
panels = [
    ["Chen", "Chen-10-MH-panel.txt", "Chen_for_haplostats_allele_note.tsv", "Chen_site_integrity_summary.xlsx"],
    ["Zhu", "Zhu-13-MH-panel.txt", "Zhu_for_haplostats_allele_note.tsv", "Zhu_site_integrity_summary.xlsx"],
]
source_map = {
    "phased": "1KGP 30x high-coverage release",
    "raw": "1KGP 30x raw VCF",
    "absent": "Not in 1KGP 30x",
}

for prefix, mh_name, note_name, out_name in panels:
    note = open(os.path.join(base_dir, note_name), "r", encoding="utf-8")
    rs_source = {}
    for line in note:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 2 or cols[0] == "rsid":
            continue
        rs_source[cols[0]] = source_map[cols[1]]
    note.close()

    src = open(os.path.join(base_dir, mh_name), "r", encoding="utf-8")
    mh_lines = [line.rstrip("\n") for line in src if line.strip() != ""]
    src.close()

    rows = []
    i = 0
    while i + 1 < len(mh_lines):
        if not mh_lines[i].startswith(">"):
            i += 1
            continue
        mh = mh_lines[i].lstrip(">")
        snps = mh_lines[i + 1].split()
        for j, snp in enumerate(snps):
            if snp not in rs_source:
                raise SystemExit("Missing source for " + snp)
            rows.append({
                "MH": mh if j == 0 else "",
                "SNP": snp,
                "Source": rs_source[snp],
            })
        i += 2

    out_file = os.path.join(base_dir, out_name)
    out = pd.DataFrame(rows, columns=["MH", "SNP", "Source"])
    out.to_excel(out_file, index=False)
    n_mh = sum(1 for r in rows if r["MH"] != "")
    n_release = sum(1 for r in rows if r["Source"] == source_map["phased"])
    n_raw = sum(1 for r in rows if r["Source"] == source_map["raw"])
    n_absent = sum(1 for r in rows if r["Source"] == source_map["absent"])
    print(prefix + " MHs: " + str(n_mh))
    print(prefix + " SNPs: " + str(len(rows)))
    print(prefix + " high-coverage release: " + str(n_release))
    print(prefix + " raw VCF: " + str(n_raw))
    print(prefix + " not in 1KGP 30x: " + str(n_absent))
    print("wrote " + out_file)
