# -*- coding: utf-8 -*-
# Build an unphased PLINK ped/map for haplo.stats from the phased VCF and the raw VCF.

import gzip
import os

base_dir = os.path.dirname(os.path.abspath(__file__))
mh_file = os.path.join(base_dir, "03_selected_MHs_renamed.txt")
phased_vcf = os.path.join(base_dir, "MH_grch38_genotypes.vcf")
raw_vcf = os.path.join(base_dir, "raw_vcf_recovered", "MH_raw_exact_sites.vcf.gz")
pos_file = os.path.join(base_dir, "MH_grch38_not_found_chrpos.txt")
psam_file = os.path.normpath(os.path.join(base_dir, "..", "data", "1000g.3202sample.GRCh38.contig.plink", "hg38_corrected.psam"))
bim_file = os.path.normpath(os.path.join(base_dir, "..", "02_preprocess_1kgp3", "all_phase3_autosome_snv_clean_plink1.bim"))
map_file = os.path.join(base_dir, "MH_for_haplostats.map")
ped_file = os.path.join(base_dir, "MH_for_haplostats.ped")
note_file = os.path.join(base_dir, "MH_for_haplostats_allele_note.tsv")
old_to_current = {"rs75677085": "rs180818"}

src = open(mh_file, "r", encoding="utf-8")
mh_lines = [line.rstrip("\n") for line in src if line.strip() != ""]
src.close()
groups = []
snp_order = []
seen = {}
i = 0
while i + 2 < len(mh_lines):
    snps = mh_lines[i + 2].split()
    groups.append([mh_lines[i], mh_lines[i + 1], snps])
    for snp in snps:
        if snp not in seen:
            seen[snp] = 1
            snp_order.append(snp)
    i += 3
print("groups: " + str(len(groups)))
print("unique SNPs: " + str(len(snp_order)))

want_bim = {}
for snp in snp_order:
    want_bim[snp] = snp
want_bim["rs75677085"] = "rs180818"
bim_alleles = {}
bim = open(bim_file, "r", encoding="utf-8", errors="replace")
left = len(want_bim)
for line in bim:
    if left == 0:
        break
    cols = line.split()
    if len(cols) < 6 or cols[1] not in want_bim:
        continue
    current = want_bim[cols[1]]
    pair = []
    for base in (cols[4], cols[5]):
        if base != "0" and base not in pair:
            pair.append(base)
    bim_alleles[current] = pair
    left -= 1
bim.close()
print("bim allele pairs: " + str(len(bim_alleles)))

psam = open(psam_file, "r", encoding="utf-8")
samples = []
sample_index = {}
for line in psam:
    if line.startswith("#") or line.strip() == "":
        continue
    cols = line.rstrip("\n").split()
    iid = cols[0]
    sex = cols[3] if len(cols) > 3 else "0"
    sample_index[iid] = len(samples)
    samples.append([iid, sex])
psam.close()
n_sample = len(samples)
print("samples: " + str(n_sample))

pos_to_rs = {}
pos_in = open(pos_file, "r", encoding="utf-8")
for line in pos_in:
    if line.startswith("grch38_pos") or line.strip() == "":
        continue
    cols = line.rstrip("\n").split("\t")
    pos_to_rs[cols[0]] = cols[2]
pos_in.close()

# rsid -> list of [chrom, pos, ref, [alt, ...], [gt, ...]]
records = {}

def remember(bucket, chrom, pos, ref, alt, gts):
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    alts = alt.split(",")
    if bucket not in records:
        records[bucket] = []
    records[bucket].append([chrom, pos, ref, alts, gts])

phased = open(phased_vcf, "r", encoding="utf-8")
phased_samples = []
for line in phased:
    if line.startswith("##"):
        continue
    if line.startswith("#CHROM"):
        phased_samples = line.rstrip("\n").split("\t")[9:]
        continue
    cols = line.rstrip("\n").split("\t")
    fmt = cols[8].split(":")
    gt_at = fmt.index("GT") if "GT" in fmt else 0
    gts = []
    for cell in cols[9:]:
        gts.append(cell.split(":")[gt_at])
    remember(cols[2], cols[0], cols[1], cols[3], cols[4], gts)
phased.close()

raw = gzip.open(raw_vcf, "rt", encoding="utf-8")
raw_samples = []
for line in raw:
    if line.startswith("##"):
        continue
    if line.startswith("#CHROM"):
        raw_samples = line.rstrip("\n").split("\t")[9:]
        continue
    cols = line.rstrip("\n").split("\t")
    chrom = cols[0][3:] if cols[0].startswith("chr") else cols[0]
    key = "chr" + chrom + ":" + cols[1]
    rsid = pos_to_rs.get(key, "")
    if rsid == "" or rsid in records:
        continue
    fmt = cols[8].split(":")
    gt_at = fmt.index("GT") if "GT" in fmt else 0
    gts = []
    for cell in cols[9:]:
        gts.append(cell.split(":")[gt_at])
    remember(rsid, cols[0], cols[1], cols[3], cols[4], gts)
raw.close()

phased_at = {}
for k in range(len(phased_samples)):
    phased_at[phased_samples[k]] = k
raw_at = {}
for k in range(len(raw_samples)):
    raw_at[raw_samples[k]] = k

geno = {}
info = {}
for rsid in snp_order:
    if rsid not in records:
        continue
    rows = records[rsid]
    source = "phased" if rsid not in pos_to_rs.values() and rows else "raw"
    # phased ids are the VCF ID; raw ids were added only when absent from records
    if rows[0] and rsid not in pos_to_rs.values():
        source = "phased"
        col_at = phased_at
    else:
        source = "raw"
        col_at = raw_at
    # A site recovered from the raw file is not in the phased VCF.
    if source == "phased":
        allowed = []
        for row in rows:
            if row[2][:1] in "ACGT" and row[2][:1] not in allowed:
                allowed.append(row[2][:1])
            for alt in row[3]:
                if alt[:1] in "ACGT" and alt[:1] not in allowed:
                    allowed.append(alt[:1])
    else:
        allowed = bim_alleles.get(rsid, [])
    calls = []
    n_kept = 0
    for sample in samples:
        if sample[0] not in col_at:
            calls.append(["0", "0"])
            continue
        s = col_at[sample[0]]
        hap_alt = [[], []]
        hap_ref = [False, False]
        bad = False
        ref_base = ""
        for row in rows:
            token = row[4][s]
            parts = token.replace("|", "/").split("/")
            if len(parts) != 2:
                bad = True
                break
            allele_list = [row[2]] + row[3]
            bases = []
            for part in parts:
                if part == "." or part == "":
                    bad = True
                    break
                idx = int(part)
                if idx < 0 or idx >= len(allele_list):
                    bad = True
                    break
                allele = allele_list[idx]
                if allele == "*" or allele == "" or allele[0] not in "ACGT":
                    bad = True
                    break
                bases.append(allele[0])
            if bad:
                break
            if ref_base == "":
                ref_base = row[2][0]
            for h in range(2):
                if bases[h] == row[2][0]:
                    hap_ref[h] = True
                else:
                    if bases[h] not in hap_alt[h]:
                        hap_alt[h].append(bases[h])
        out = ["0", "0"]
        if not bad and ref_base != "":
            out = []
            for h in range(2):
                if len(hap_alt[h]) == 1:
                    out.append(hap_alt[h][0])
                elif len(hap_alt[h]) == 0 and hap_ref[h]:
                    out.append(ref_base)
                else:
                    out = []
                    break
            if len(out) != 2:
                out = ["0", "0"]
            elif source == "raw":
                if out[0] not in allowed or out[1] not in allowed:
                    out = ["0", "0"]
        if out[0] != "0":
            n_kept += 1
        calls.append(out)
    geno[rsid] = calls
    info[rsid] = [rows[0][0], rows[0][1], source, ",".join(allowed), n_kept, n_sample - n_kept]

keep = []
for snp in snp_order:
    if snp in geno:
        keep.append(snp)
print("kept SNPs: " + str(len(keep)))
print("dropped SNPs: " + str(len(snp_order) - len(keep)))

map_out = open(map_file, "w", encoding="utf-8")
for snp in keep:
    chrom, pos, source, alleles, n_kept, n_missing = info[snp]
    map_out.write("\t".join([chrom, snp, "0", pos]) + "\n")
map_out.close()

ped_out = open(ped_file, "w", encoding="utf-8")
for s in range(n_sample):
    row = ["0", samples[s][0], "0", "0", samples[s][1], "-9"]
    for snp in keep:
        row.append(geno[snp][s][0])
        row.append(geno[snp][s][1])
    ped_out.write("\t".join(row) + "\n")
ped_out.close()

note = open(note_file, "w", encoding="utf-8")
note.write("rsid\tsource\talleles\tn_kept\tn_missing\n")
n_absent = 0
for snp in snp_order:
    if snp in info:
        chrom, pos, source, alleles, n_kept, n_missing = info[snp]
        note.write("\t".join([snp, source, alleles, str(n_kept), str(n_missing)]) + "\n")
    else:
        n_absent += 1
        alleles = ",".join(bim_alleles.get(snp, []))
        note.write("\t".join([snp, "absent", alleles, "0", str(n_sample)]) + "\n")
note.close()
print("absent SNPs: " + str(n_absent))
print("map: " + map_file)
print("ped: " + ped_file)
print("note: " + note_file)
