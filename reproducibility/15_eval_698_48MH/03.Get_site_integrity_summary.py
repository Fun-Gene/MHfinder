# Build a site-integrity table for selected MHs.
# Source labels: 1KGP 30x high-coverage release, 1KGP 30x raw VCF, or not in 1KGP 30x.

import os
import pandas as pd

base_dir = os.path.dirname(os.path.abspath(__file__))
mh_file = os.path.join(base_dir, "03_selected_MHs_renamed.txt")
note_file = os.path.join(base_dir, "MH_for_haplostats_allele_note.tsv")
out_file = os.path.join(base_dir, "MH_site_integrity_summary.xlsx")

source_map = {
    "phased": "1KGP 30x high-coverage release",
    "raw": "1KGP 30x raw VCF",
    "absent": "Not in 1KGP 30x",
}

note = open(note_file, "r", encoding="utf-8")
rs_source = {}
for line in note:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 2 or cols[0] == "rsid":
        continue
    rs_source[cols[0]] = source_map[cols[1]]
note.close()

src = open(mh_file, "r", encoding="utf-8")
mh_lines = [line.rstrip("\n") for line in src if line.strip() != ""]
src.close()

rows = []
i = 0
while i + 2 < len(mh_lines):
    mh_name = mh_lines[i].lstrip(">")
    snps = mh_lines[i + 2].split()
    for j, snp in enumerate(snps):
        if snp not in rs_source:
            raise SystemExit("Missing source for " + snp)
        rows.append({
            "MH": mh_name if j == 0 else "",
            "SNP": snp,
            "Source": rs_source[snp],
        })
    i += 3

out = pd.DataFrame(rows, columns=["MH", "SNP", "Source"])
out.to_excel(out_file, index=False)
print("MHs: " + str(sum(1 for r in rows if r["MH"] != "")))
print("SNPs: " + str(len(rows)))
print("wrote " + out_file)
