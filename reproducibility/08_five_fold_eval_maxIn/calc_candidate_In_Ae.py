#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compute In, per-population Ae, and mean Ae for every candidate microhaplotype
in each of the five training folds.

Genotypes come from the phased all_phase3_autosome_snv_clean.pgen file and are
read with pgenlib. Each person contributes two haplotypes. The Ae and In
formulas match MHfinder scgwas_screen.py. There are no command-line arguments.
Paths are relative to this script.
"""

import os
import sys
import time
import subprocess
import numpy as np

try:
    import pgenlib
except ImportError:
    print("pgenlib was not found. Install it in the mhfinder environment before running this script.", flush=True)
    sys.exit(1)
if not hasattr(pgenlib.PgenReader, "read_alleles_and_phasepresent"):
    print("This pgenlib build has no read_alleles_and_phasepresent, so the two haplotypes cannot be read.", flush=True)
    sys.exit(1)

base_dir = os.path.dirname(os.path.abspath(__file__))
cand_root = os.path.normpath(os.path.join(base_dir, "..", "05_five_fold_scgwas"))
split_root = os.path.normpath(os.path.join(base_dir, "..", "04_split_5fold_plink"))
pfile_prefix = os.path.normpath(os.path.join(
    base_dir, "..", "02_preprocess_1kgp3", "all_phase3_autosome_snv_clean"))
work_dir = os.path.join(base_dir, "work")
subset_prefix = os.path.join(work_dir, "union_phased")
snplist_path = os.path.join(work_dir, "union_snps.txt")

pop_order = ["AFR", "AMR", "EAS", "EUR", "SAS"]
# Before the full run, compare the two counters on the first markers of fold 1.
check_n = 300
# Maximum SNP-row span of one marker batch. A wider span is split so the copy stays small.
batch_span = 20000
batch_mh = 8192
# A single marker spanning this many rows is not local. Stop instead of copying a huge slice.
max_mh_span = 100000
missing_code = np.uint8(255)


def pack_haplotypes(matrix, rows_flat, offsets, ids, train_hap_cols):
    """Pack equal-length markers into one integer per haplotype. Missing haplotypes use 2**length."""
    ids = np.asarray(ids, dtype=np.int64)
    n_batch = int(ids.shape[0])
    if n_batch == 0:
        print("Internal error: empty marker batch.", flush=True)
        sys.exit(1)
    length = int(offsets[int(ids[0]) + 1] - offsets[int(ids[0])])
    idx = np.empty((n_batch, length), dtype=np.int32)
    span_lo = None
    span_hi = None
    for t in range(n_batch):
        i = int(ids[t])
        start = int(offsets[i])
        end = int(offsets[i + 1])
        if end - start != length:
            print("Internal error: markers in one batch do not have the same SNP count.", flush=True)
            sys.exit(1)
        part = rows_flat[start:end]
        idx[t, :] = part
        lo_i = int(part.min())
        hi_i = int(part.max())
        if span_lo is None or lo_i < span_lo:
            span_lo = lo_i
        if span_hi is None or hi_i > span_hi:
            span_hi = hi_i
    if span_hi - span_lo > max_mh_span:
        print("A marker spans too much of the genome. Stopping. First index in this batch (0-based) is %d." % int(ids[0]), flush=True)
        sys.exit(1)
    idx = idx - np.int32(span_lo)
    # Keep only the two haplotype columns of this fold's training samples.
    window = matrix[span_lo:span_hi + 1][:, train_hap_cols]
    block = window[idx]
    miss = np.any(block == missing_code, axis=1)
    codes = np.zeros((n_batch, train_hap_cols.shape[0]), dtype=np.uint32)
    for j in range(length):
        piece = block[:, j, :].astype(np.uint32)
        codes |= piece << np.uint32(j)
    sentinel = np.uint32(1) << np.uint32(length)
    codes[miss] = sentinel
    return codes, sentinel


def score_bincount(codes, sentinel, pop_bounds):
    """Count haplotypes for a batch with bincount. Used when length is at most 16."""
    n_batch = int(codes.shape[0])
    allele_slots = int(sentinel)
    shift = allele_slots.bit_length()
    ae = np.full((n_batch, 5), np.nan, dtype=np.float64)
    counts_pop = []
    for k in range(5):
        start, end = pop_bounds[k]
        sub = codes[:, start:end]
        row_id = np.arange(n_batch, dtype=np.int64)[:, None]
        keys = sub.astype(np.int64) + (row_id << np.int64(shift))
        counts = np.bincount(keys.ravel(), minlength=n_batch << shift)
        counts = counts.reshape(n_batch, 1 << shift)
        obs = counts[:, :allele_slots]
        n_hap = obs.sum(axis=1).astype(np.float64)
        sum_sq = np.einsum("ij,ij->i", obs, obs, dtype=np.float64)
        good = n_hap > 0
        ae[good, k] = (n_hap[good] * n_hap[good]) / sum_sq[good]
        counts_pop.append(obs)
    counts = np.stack(counts_pop, axis=0).astype(np.float64)
    totals = counts.sum(axis=2)
    present = totals > 0
    k_pop = present.sum(axis=0)
    freqs = np.zeros(counts.shape, dtype=np.float64)
    for k in range(5):
        good = present[k]
        freqs[k, good, :] = counts[k, good, :] / totals[k, good, None]
    k_safe = np.maximum(k_pop, 1)
    p_bar = (freqs * present[:, :, None]).sum(axis=0) / k_safe[:, None]
    positive_bar = p_bar > 0
    term1 = -np.sum(np.where(positive_bar, p_bar * np.log(np.where(positive_bar, p_bar, 1.0)), 0.0), axis=1)
    positive_freq = freqs > 0
    term2 = np.sum(
        np.where(positive_freq, (freqs / k_safe[None, :, None]) * np.log(np.where(positive_freq, freqs, 1.0)), 0.0),
        axis=(0, 2))
    in_val = term1 + term2
    in_val[k_pop < 2] = 0.0
    mean_ae = mean_of_finite(ae)
    return ae, in_val, mean_ae


def score_unique(codes, sentinel, pop_bounds):
    """Count one marker at a time with unique. This checks bincount, and it is the full-run path when length exceeds 16."""
    n_batch = int(codes.shape[0])
    ae = np.full((n_batch, 5), np.nan, dtype=np.float64)
    in_val = np.full(n_batch, np.nan, dtype=np.float64)
    for i in range(n_batch):
        row = codes[i]
        freq_rows = []
        for k in range(5):
            start, end = pop_bounds[k]
            hap = row[start:end]
            hap = hap[hap != sentinel]
            n_hap = int(hap.shape[0])
            if n_hap == 0:
                freq_rows.append(None)
                continue
            uniq, cnt = np.unique(hap, return_counts=True)
            ae[i, k] = (n_hap * n_hap) / float(np.dot(cnt, cnt))
            freq_rows.append((uniq.astype(np.int64), cnt.astype(np.float64) / float(n_hap)))
        present = []
        for k in range(5):
            if freq_rows[k] is not None:
                present.append(k)
        k_pop = len(present)
        if k_pop < 2:
            in_val[i] = 0.0
            continue
        allele_to_col = {}
        for k in present:
            for allele in freq_rows[k][0].tolist():
                if allele not in allele_to_col:
                    allele_to_col[allele] = len(allele_to_col)
        freqs = np.zeros((k_pop, len(allele_to_col)), dtype=np.float64)
        for ii in range(k_pop):
            uniq, freq = freq_rows[present[ii]]
            for t in range(int(uniq.shape[0])):
                freqs[ii, allele_to_col[int(uniq[t])]] = freq[t]
        p_bar = freqs.mean(axis=0)
        positive_bar = p_bar > 0
        term1 = -np.sum(np.where(positive_bar, p_bar * np.log(np.where(positive_bar, p_bar, 1.0)), 0.0))
        positive_freq = freqs > 0
        term2 = np.sum(np.where(positive_freq, (freqs / float(k_pop)) * np.log(np.where(positive_freq, freqs, 1.0)), 0.0))
        in_val[i] = float(term1 + term2)
    mean_ae = mean_of_finite(ae)
    return ae, in_val, mean_ae


def mean_of_finite(ae):
    """Unweighted mean across populations. A population with no haplotypes is left out."""
    finite = np.isfinite(ae)
    count = finite.sum(axis=1)
    total = np.where(finite, ae, 0.0).sum(axis=1)
    mean_ae = np.full(ae.shape[0], np.nan, dtype=np.float64)
    good = count > 0
    mean_ae[good] = total[good] / count[good]
    return mean_ae


def batch_size_for_length(length):
    if length > 16:
        return 200
    allele_slots = 1 << length
    by_bincount = 8000000 // (1 << (length + 1))
    by_table = 2000000 // allele_slots
    return max(1, min(4096, by_bincount, by_table))


def fill_scores(matrix, rows_flat, offsets, lo, hi, train_hap_cols, pop_bounds, in_out, ae_out, mean_out, fold_id, n_mh):
    """Score markers in genomic order. Results stay in candidate-file order."""
    order = np.argsort(lo, kind="mergesort")
    lengths = np.diff(offsets)
    cursor = 0
    n_done = 0
    last_report = 0
    while cursor < n_mh:
        start_cursor = cursor
        first = int(order[cursor])
        span_lo = int(lo[first])
        span_hi = int(hi[first])
        cursor += 1
        while cursor < n_mh and (cursor - start_cursor) < batch_mh:
            j = int(order[cursor])
            new_hi = span_hi if span_hi > int(hi[j]) else int(hi[j])
            if new_hi - span_lo > batch_span:
                break
            span_hi = new_hi
            cursor += 1
        batch_ids = order[start_cursor:cursor]
        if int(hi[int(batch_ids[0])]) - int(lo[int(batch_ids[0])]) > max_mh_span:
            print("fold %d has a marker spanning more than %d SNP rows. Stopping. Index (0-based) is %d." % (
                fold_id, max_mh_span, int(batch_ids[0])), flush=True)
            sys.exit(1)
        batch_lengths = lengths[batch_ids]
        for length in np.unique(batch_lengths):
            length = int(length)
            ids = batch_ids[batch_lengths == length]
            step = batch_size_for_length(length)
            for start in range(0, int(ids.shape[0]), step):
                part = ids[start:start + step]
                codes, sentinel = pack_haplotypes(matrix, rows_flat, offsets, part, train_hap_cols)
                if length <= 16:
                    ae, in_val, mean_ae = score_bincount(codes, sentinel, pop_bounds)
                else:
                    ae, in_val, mean_ae = score_unique(codes, sentinel, pop_bounds)
                in_out[part] = in_val
                ae_out[part, :] = ae
                mean_out[part] = mean_ae
                del codes
        n_done += int(batch_ids.shape[0])
        if n_done - last_report >= 100000 or n_done == n_mh:
            print("fold %d finished %d / %d" % (fold_id, n_done, n_mh), flush=True)
            last_report = n_done


def format_number(value):
    if value != value:
        return "NA"
    return "%.10f" % value


print("Computing In and Ae for candidate markers in 5 folds. A check runs before the results are written.", flush=True)
os.makedirs(work_dir, exist_ok=True)

# Union of SNPs used by the five candidate lists. Extract once and reuse for every fold.
print("Reading candidate markers from 5 folds and collecting the SNP union.", flush=True)
union_snps = set()
for fold_id in [1, 2, 3, 4, 5]:
    cand_path = os.path.join(cand_root, "fold_" + str(fold_id), "02_candidate_MHs.txt")
    if not os.path.exists(cand_path):
        print("Candidate file not found: " + cand_path, flush=True)
        sys.exit(1)
    infile = open(cand_path, "r", encoding="utf-8")
    infile.readline()
    n_line = 0
    for line in infile:
        line = line.strip()
        if line == "":
            continue
        if "|" not in line:
            print("Unexpected candidate-file format: " + cand_path, flush=True)
            infile.close()
            sys.exit(1)
        name = line.split("|", 1)[1]
        for snp in name.split("-"):
            if snp == "":
                print("Candidate marker has an empty SNP name: " + name, flush=True)
                infile.close()
                sys.exit(1)
            union_snps.add(snp)
        n_line += 1
    infile.close()
    print("fold %d has %d candidate markers" % (fold_id, n_line), flush=True)
print("SNP union has %d SNPs" % len(union_snps), flush=True)

# Skip plink2 when the union is unchanged and the subset pgen is complete.
need_extract = True
subset_pgen = subset_prefix + ".pgen"
subset_pvar = subset_prefix + ".pvar"
subset_psam = subset_prefix + ".psam"
if os.path.exists(snplist_path) and os.path.exists(subset_pgen) and os.path.exists(subset_pvar) and os.path.exists(subset_psam):
    old_snps = set()
    infile = open(snplist_path, "r", encoding="utf-8")
    for line in infile:
        text = line.strip()
        if text != "":
            old_snps.add(text)
    infile.close()
    n_var_file = 0
    infile = open(subset_pvar, "r", encoding="utf-8")
    for line in infile:
        if not line.startswith("#"):
            n_var_file += 1
    infile.close()
    if old_snps == union_snps and n_var_file == len(union_snps):
        need_extract = False
        print("work/union_phased already matches the SNP union. Skipping the plink2 extract.", flush=True)

if need_extract:
    print("Writing the SNP list and extracting with plink2. All samples and phase are kept.", flush=True)
    outfile = open(snplist_path, "w", encoding="utf-8")
    for snp in sorted(union_snps):
        outfile.write(snp + "\n")
    outfile.close()
    for ext in [".pgen", ".pvar", ".psam", ".log", ".pgen.pgi"]:
        old_path = subset_prefix + ext
        if os.path.exists(old_path):
            os.remove(old_path)
    t0 = time.time()
    try:
        result = subprocess.run([
            "plink2",
            "--threads", "16",
            "--pfile", pfile_prefix,
            "--extract", snplist_path,
            "--make-pgen",
            "--out", subset_prefix,
        ], check=False)
    except FileNotFoundError:
        print("plink2 was not found. Make sure it is on PATH.", flush=True)
        sys.exit(1)
    if result.returncode != 0:
        print("plink2 extract failed with exit code %d. See work/union_phased.log." % result.returncode, flush=True)
        sys.exit(1)
    print("plink2 extract finished in %.1f minutes." % ((time.time() - t0) / 60.0), flush=True)

print("Reading the extracted pvar and mapping each SNP to a row.", flush=True)
snp_to_row = {}
row_ids = []
infile = open(subset_pvar, "r", encoding="utf-8")
for line in infile:
    if line.startswith("#"):
        continue
    parts = line.split()
    snp_id = parts[2]
    if snp_id in snp_to_row:
        print("Duplicate SNP in the extracted pvar: " + snp_id, flush=True)
        infile.close()
        sys.exit(1)
    snp_to_row[snp_id] = len(row_ids)
    row_ids.append(snp_id)
infile.close()
missing_snps = []
for snp in union_snps:
    if snp not in snp_to_row:
        missing_snps.append(snp)
        if len(missing_snps) >= 5:
            break
if len(missing_snps) > 0:
    print("Some candidate SNPs are absent from the extracted pgen, for example: " + ", ".join(missing_snps), flush=True)
    sys.exit(1)
if len(row_ids) != len(union_snps):
    print("The extracted SNP count does not match the union.", flush=True)
    sys.exit(1)

print("Reading sample order from the psam.", flush=True)
sample_iids = []
infile = open(subset_psam, "r", encoding="utf-8")
header = infile.readline().rstrip("\n").split("\t")
if "#IID" in header:
    iid_col = header.index("#IID")
elif "IID" in header:
    iid_col = header.index("IID")
else:
    print("The psam file has no IID column.", flush=True)
    infile.close()
    sys.exit(1)
for line in infile:
    parts = line.rstrip("\n").split("\t")
    sample_iids.append(parts[iid_col])
infile.close()
iid_to_sample = {}
for i in range(len(sample_iids)):
    iid_to_sample[sample_iids[i]] = i

print("Reading phased genotypes with pgenlib.", flush=True)
reader = pgenlib.PgenReader(subset_pgen.encode("utf-8"))
n_variants = int(reader.get_variant_ct())
n_samples = int(reader.get_raw_sample_ct())
if n_variants != len(row_ids):
    print("pgen variant count %d does not match the pvar row count %d." % (n_variants, len(row_ids)), flush=True)
    reader.close()
    sys.exit(1)
if n_samples != len(sample_iids):
    print("pgen sample count %d does not match the psam row count %d." % (n_samples, len(sample_iids)), flush=True)
    reader.close()
    sys.exit(1)
if not reader.hardcall_phase_present():
    print("This pgen has no explicit phase information. Stopping.", flush=True)
    reader.close()
    sys.exit(1)

# Rows are SNPs. Columns are the two haplotypes of each sample: columns 2i and 2i+1.
matrix = np.empty((n_variants, n_samples * 2), dtype=np.uint8)
allele_buf = np.empty(n_samples * 2, dtype=np.int32)
phase_buf = np.empty(n_samples, dtype=np.uint8)
n_missing_calls = 0
n_unphased_het = 0
t0 = time.time()
for vi in range(n_variants):
    reader.read_alleles_and_phasepresent(vi, allele_buf, phase_buf)
    a0 = allele_buf[0::2]
    a1 = allele_buf[1::2]
    invalid = (a0 < -9) | (a1 < -9) | (a0 > 1) | (a1 > 1)
    if np.any(invalid):
        print("Variant %s has an allele other than 0/1. Stopping." % row_ids[vi], flush=True)
        reader.close()
        sys.exit(1)
    # Missing calls and unphased heterozygotes are missing on both haplotypes.
    # Homozygotes do not need a phase bit.
    known = (phase_buf != 0) & (a0 >= 0) & (a1 >= 0)
    row0 = matrix[vi, 0::2]
    row1 = matrix[vi, 1::2]
    row0[:] = missing_code
    row1[:] = missing_code
    row0[known] = a0[known]
    row1[known] = a1[known]
    n_missing_calls += int(np.count_nonzero((a0 < 0) | (a1 < 0)))
    n_unphased_het += int(np.count_nonzero((phase_buf == 0) & (a0 >= 0) & (a1 >= 0)))
    if vi % 200000 == 0:
        print("Read %d / %d SNPs" % (vi, n_variants), flush=True)
reader.close()
print("Genotypes loaded in %.1f minutes. Missing genotypes: %d. Unphased heterozygotes: %d." % (
    (time.time() - t0) / 60.0, n_missing_calls, n_unphased_het), flush=True)

for fold_id in [1, 2, 3, 4, 5]:
    print("Starting fold %d" % fold_id, flush=True)
    info_path = os.path.join(split_root, "fold_" + str(fold_id), "sample_info_train.tsv")
    keep_path = os.path.join(split_root, "fold_" + str(fold_id), "keep_train.txt")
    cand_path = os.path.join(cand_root, "fold_" + str(fold_id), "02_candidate_MHs.txt")
    selected_path = os.path.join(cand_root, "fold_" + str(fold_id), "03_selected_MHs.txt")

    keep_iids = []
    infile = open(keep_path, "r", encoding="utf-8")
    for line in infile:
        parts = line.split()
        if len(parts) >= 2:
            keep_iids.append(parts[1])
    infile.close()

    pop_to_samples = {}
    for pop in pop_order:
        pop_to_samples[pop] = []
    info_iids = []
    infile = open(info_path, "r", encoding="utf-8")
    header = infile.readline().rstrip("\n").split("\t")
    if header[:3] != ["FID", "IID", "population"]:
        print("sample_info_train.tsv header is not FID, IID, population: " + info_path, flush=True)
        infile.close()
        sys.exit(1)
    for line in infile:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        iid = parts[1]
        pop = parts[2]
        if iid not in iid_to_sample:
            print("Training sample is absent from the psam: " + iid, flush=True)
            infile.close()
            sys.exit(1)
        if pop not in pop_to_samples:
            print("Unknown population " + pop + " for sample " + iid, flush=True)
            infile.close()
            sys.exit(1)
        pop_to_samples[pop].append(iid_to_sample[iid])
        info_iids.append(iid)
    infile.close()
    if len(info_iids) != len(set(info_iids)):
        print("sample_info_train.tsv contains duplicate samples: " + info_path, flush=True)
        sys.exit(1)
    if len(keep_iids) != len(info_iids) or set(keep_iids) != set(info_iids):
        print("keep_train.txt and sample_info_train.tsv list different samples: " + keep_path, flush=True)
        sys.exit(1)
    for pop in pop_order:
        if len(pop_to_samples[pop]) == 0:
            print("fold %d training set has no samples in %s" % (fold_id, pop), flush=True)
            sys.exit(1)

    # Haplotype columns are ordered AFR, AMR, EAS, EUR, SAS, with two columns per person.
    train_hap_cols = []
    pop_bounds = []
    hap_cursor = 0
    for pop in pop_order:
        for sample_index in pop_to_samples[pop]:
            train_hap_cols.append(2 * sample_index)
            train_hap_cols.append(2 * sample_index + 1)
        next_cursor = hap_cursor + 2 * len(pop_to_samples[pop])
        pop_bounds.append((hap_cursor, next_cursor))
        print("fold %d %s training samples: %d" % (fold_id, pop, len(pop_to_samples[pop])), flush=True)
        hap_cursor = next_cursor
    train_hap_cols = np.asarray(train_hap_cols, dtype=np.int32)

    mh_names = []
    rows_list = []
    offset_list = [0]
    infile = open(cand_path, "r", encoding="utf-8")
    infile.readline()
    for line in infile:
        line = line.strip()
        if line == "":
            continue
        name = line.split("|", 1)[1]
        snps = name.split("-")
        for snp in snps:
            if snp not in snp_to_row:
                print("Candidate SNP is absent from the genotype matrix: " + snp, flush=True)
                infile.close()
                sys.exit(1)
            rows_list.append(snp_to_row[snp])
        mh_names.append(name)
        offset_list.append(len(rows_list))
    infile.close()
    n_mh = len(mh_names)
    rows_flat = np.asarray(rows_list, dtype=np.int32)
    offsets = np.asarray(offset_list, dtype=np.int64)
    del rows_list
    del offset_list
    if n_mh == 0:
        print("Candidate file contains no markers: " + cand_path, flush=True)
        sys.exit(1)
    lo = np.minimum.reduceat(rows_flat, offsets[:-1])
    hi = np.maximum.reduceat(rows_flat, offsets[:-1])
    print("fold %d loaded %d candidate markers" % (fold_id, n_mh), flush=True)

    if fold_id == 1:
        if n_mh < check_n:
            use_n = n_mh
        else:
            use_n = check_n
        print("Checking the first %d markers of fold 1. bincount and unique counts must match." % use_n, flush=True)
        check_ids = np.arange(use_n, dtype=np.int64)
        check_lengths = np.diff(offsets)[:use_n]
        compared = 0
        max_in_diff = 0.0
        max_ae_diff = 0.0
        for length in sorted(set(check_lengths.tolist())):
            length = int(length)
            ids = check_ids[check_lengths == length]
            if length > 16:
                print("%d of them have length %d. The full run counts those one by one, so they are left out of the bincount check." % (int(ids.shape[0]), length), flush=True)
                continue
            step = batch_size_for_length(length)
            for start in range(0, int(ids.shape[0]), step):
                part = ids[start:start + step]
                codes, sentinel = pack_haplotypes(matrix, rows_flat, offsets, part, train_hap_cols)
                ae1, in1, mean1 = score_bincount(codes, sentinel, pop_bounds)
                ae2, in2, mean2 = score_unique(codes, sentinel, pop_bounds)
                same_in = np.allclose(in1, in2, rtol=1e-8, atol=1e-8, equal_nan=True)
                same_ae = np.allclose(ae1, ae2, rtol=1e-8, atol=1e-8, equal_nan=True)
                same_mean = np.allclose(mean1, mean2, rtol=1e-8, atol=1e-8, equal_nan=True)
                if (not same_in) or (not same_ae) or (not same_mean):
                    bad = None
                    for t in range(int(part.shape[0])):
                        if not np.allclose(in1[t], in2[t], rtol=1e-8, atol=1e-8, equal_nan=True):
                            bad = t
                            break
                        if not np.allclose(ae1[t], ae2[t], rtol=1e-8, atol=1e-8, equal_nan=True):
                            bad = t
                            break
                    if bad is None:
                        bad = 0
                    mh_index = int(part[bad])
                    print("Check failed. Marker %d in the fold 1 candidate file disagrees between the two counters." % (mh_index + 1), flush=True)
                    print("MH: " + mh_names[mh_index], flush=True)
                    print("bincount In=%s  unique In=%s" % (format_number(in1[bad]), format_number(in2[bad])), flush=True)
                    print("bincount mean_Ae=%s  unique mean_Ae=%s" % (format_number(mean1[bad]), format_number(mean2[bad])), flush=True)
                    for k in range(5):
                        print("bincount %s=%s  unique %s=%s" % (
                            pop_order[k], format_number(ae1[bad, k]), pop_order[k], format_number(ae2[bad, k])), flush=True)
                    sys.exit(1)
                in_diff = np.nanmax(np.abs(in1 - in2))
                ae_diff = np.nanmax(np.abs(ae1 - ae2))
                if in_diff > max_in_diff:
                    max_in_diff = float(in_diff)
                if ae_diff > max_ae_diff:
                    max_ae_diff = float(ae_diff)
                compared += int(part.shape[0])
                del codes
        if compared == 0:
            print("All of the first %d markers are longer than 16 SNPs, so the bincount check cannot run. Stopping." % use_n, flush=True)
            sys.exit(1)
        print("Check passed. Compared %d markers. Max In difference %.3e. Max Ae difference %.3e." % (
            compared, max_in_diff, max_ae_diff), flush=True)

    in_out = np.full(n_mh, np.nan, dtype=np.float64)
    ae_out = np.full((n_mh, 5), np.nan, dtype=np.float64)
    mean_out = np.full(n_mh, np.nan, dtype=np.float64)
    t1 = time.time()
    fill_scores(matrix, rows_flat, offsets, lo, hi, train_hap_cols, pop_bounds, in_out, ae_out, mean_out, fold_id, n_mh)
    print("fold %d scoring took %.1f minutes." % (fold_id, (time.time() - t1) / 60.0), flush=True)

    out_dir = os.path.join(base_dir, "fold_" + str(fold_id))
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "All_candicate_MHs_In_avgAe.txt")
    outfile = open(out_path, "w", encoding="utf-8")
    outfile.write("MH\tIn\tmean_Ae\tAe_AFR\tAe_AMR\tAe_EAS\tAe_EUR\tAe_SAS\n")
    for i in range(n_mh):
        fields = [
            mh_names[i],
            format_number(in_out[i]),
            format_number(mean_out[i]),
            format_number(ae_out[i, 0]),
            format_number(ae_out[i, 1]),
            format_number(ae_out[i, 2]),
            format_number(ae_out[i, 3]),
            format_number(ae_out[i, 4]),
        ]
        outfile.write("\t".join(fields) + "\n")
    outfile.close()
    print("Wrote " + out_path, flush=True)

    # Ae and In in the old file were phased by haplo.stats. Print them side by side only.
    selected = {}
    if os.path.exists(selected_path):
        infile = open(selected_path, "r", encoding="utf-8")
        pending_in = None
        pending_ae = None
        for line in infile:
            line = line.rstrip("\n")
            if line.startswith(">") or line.strip() == "":
                continue
            if line.startswith("*"):
                parts = line[1:].split("\t")
                if len(parts) < 4:
                    pending_in = None
                    pending_ae = None
                    continue
                ae_text = {}
                for item in parts[2].split(","):
                    item = item.strip()
                    if "=" not in item or "(" not in item or ")" not in item:
                        continue
                    label, value = item.split("=", 1)
                    pop = label[label.find("(") + 1:label.find(")")]
                    ae_text[pop] = float(value)
                in_text = parts[3].strip()
                if in_text.startswith("In="):
                    pending_in = float(in_text.split("=", 1)[1])
                    pending_ae = ae_text
                else:
                    pending_in = None
                    pending_ae = None
            else:
                name = "-".join(line.split())
                if pending_in is not None and pending_ae is not None:
                    complete = True
                    for pop in pop_order:
                        if pop not in pending_ae:
                            complete = False
                    if complete:
                        selected[name] = (pending_in, pending_ae)
                pending_in = None
                pending_ae = None
        infile.close()
    else:
        print("Previous selected-marker file not found. Skipping the comparison: " + selected_path, flush=True)

    print("fold %d comparison with the previous selected markers. The phase sources differ, so the numbers can differ." % fold_id, flush=True)
    shown = 0
    for i in range(n_mh):
        name = mh_names[i]
        if name not in selected:
            continue
        old_in, old_ae = selected[name]
        old_values = []
        for pop in pop_order:
            old_values.append(old_ae[pop])
        old_mean = float(np.mean(np.asarray(old_values, dtype=np.float64)))
        print("MH: " + name, flush=True)
        print("  In       old=%s  new=%s" % (format_number(old_in), format_number(in_out[i])), flush=True)
        print("  mean_Ae  old=%s  new=%s" % (format_number(old_mean), format_number(mean_out[i])), flush=True)
        for k in range(5):
            print("  Ae_%s  old=%s  new=%s" % (
                pop_order[k], format_number(old_ae[pop_order[k]]), format_number(ae_out[i, k])), flush=True)
        shown += 1
        if shown >= 5:
            break
    if shown == 0:
        print("fold %d has no candidate marker that also appears in the previous selected file." % fold_id, flush=True)
    del mh_names
    del rows_flat
    del in_out
    del ae_out
    del mean_out

print("Finished. Each fold is written to All_candicate_MHs_In_avgAe.txt in its own folder.", flush=True)
