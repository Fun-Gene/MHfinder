# -*- coding: utf-8 -*-
# Check dbSNP merges, rename rsIDs, and export a VCF from the GRCh38 plink files.

import glob
import json
import os
import subprocess
import time

base_dir = os.path.dirname(os.path.abspath(__file__))
bench_root = os.path.normpath(os.path.join(base_dir, "..", "03_full_cohort_and_benchmark"))
direct_mh = os.path.join(bench_root, "03_selected_MHs.txt")
if os.path.exists(direct_mh):
    mh_file = direct_mh
else:
    candidates = sorted(glob.glob(os.path.join(bench_root, "benchmark_runs", "*", "03_selected_MHs.txt")))
    if not candidates:
        raise SystemExit("03_selected_MHs.txt not found under " + bench_root)
    mh_file = candidates[-1]
grch38_dir = os.path.normpath(os.path.join(base_dir, "..", "data", "1000g.3202sample.GRCh38.contig.plink"))
pgen_file = os.path.join(grch38_dir, "all_hg38.pgen")
pvar_file = os.path.join(grch38_dir, "all_hg38_rs.pvar")
psam_file = os.path.join(grch38_dir, "hg38_corrected.psam")
work_dir = os.path.join(base_dir, "grch38_gt_work")
cache_file = os.path.join(base_dir, "dbsnp_merge_cache.json")
rename_log = os.path.join(base_dir, "MH_dbsnp_rename_log.txt")
renamed_mh = os.path.join(base_dir, "03_selected_MHs_renamed.txt")
status_file = os.path.join(base_dir, "MH_grch38_snp_status.tsv")
missing_file = os.path.join(base_dir, "MH_grch38_not_found_chrpos.txt")
vcf_prefix = os.path.join(base_dir, "MH_grch38_genotypes")
plink2 = os.environ.get("PLINK2", "plink2")
if not os.path.exists(work_dir):
    os.makedirs(work_dir)

src = open(mh_file, "r", encoding="utf-8")
text_lines = [line.rstrip("\n") for line in src if line.strip() != ""]
src.close()

groups = []
snp_order = []
seen_snp = {}
i = 0
while i + 2 < len(text_lines):
    name = text_lines[i][1:] if text_lines[i].startswith(">") else text_lines[i]
    index_snp = text_lines[i + 1].split()[0].lstrip("*")
    snps = []
    for token in text_lines[i + 2].split():
        if token not in snps:
            snps.append(token)
        if token not in seen_snp:
            seen_snp[token] = 1
            snp_order.append(token)
    groups.append([name, index_snp, text_lines[i + 1], snps])
    i += 3
print("groups: " + str(len(groups)))
print("unique SNPs: " + str(len(snp_order)))

cache = {}
if os.path.exists(cache_file):
    cache_in = open(cache_file, "r", encoding="utf-8")
    cache = json.load(cache_in)
    cache_in.close()

rename = {}
snp_info = {}
for old_rs in snp_order:
    number = old_rs[2:]
    chain = [old_rs]
    info = None
    hop = 0
    build_note = ""
    extra_note = ""
    while hop < 6:
        if number not in cache:
            print("query dbSNP rs" + number, flush=True)
            url = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/" + number
            data = None
            attempt = 0
            while attempt < 4 and data is None:
                attempt += 1
                result = subprocess.run(["curl.exe", "-sS", "-A", "mh-rsid-lookup", "--retry", "3", "--retry-delay", "2", "--max-time", "60", url], capture_output=True)
                raw = result.stdout.decode("utf-8", errors="replace").strip()
                if raw == "":
                    time.sleep(2)
                    continue
                data = json.loads(raw)
                cache[number] = data
                time.sleep(0.35)
            if data is None:
                extra_note = "no response from dbSNP"
                break
        data = cache[number]
        if data.get("error"):
            extra_note = "rsID not in dbSNP"
            break
        if data.get("primary_snapshot_data"):
            info = data
            break
        merged_into = (data.get("merged_snapshot_data") or {}).get("merged_into") or []
        if len(merged_into) > 0:
            if build_note == "":
                build_note = str((data.get("merged_snapshot_data") or {}).get("proxy_build_id") or "")
            if len(merged_into) > 1:
                extra_note = "merged into multiple rsIDs: " + ",".join(["rs" + str(item) for item in merged_into])
            number = str(merged_into[0])
            chain.append("rs" + number)
            hop += 1
            continue
        if data.get("withdrawn_snapshot_data") is not None:
            extra_note = "withdrawn, no new name"
        else:
            extra_note = "no current rsID"
        break

    current = chain[-1]
    chrom, pos, ref, alt = "", "", "", ""
    if info is not None:
        current = "rs" + str(info.get("refsnp_id"))
        for placement in (info.get("primary_snapshot_data") or {}).get("placements_with_allele") or []:
            annot = placement.get("placement_annot") or {}
            ok = False
            for trait in annot.get("seq_id_traits_by_assembly") or []:
                if str(trait.get("assembly_name") or "").startswith("GRCh38") and trait.get("is_chromosome") and trait.get("is_top_level") and not trait.get("is_alt"):
                    ok = True
            if not ok:
                continue
            seq_id, pos0, ref, alts = "", None, "", []
            for allele in placement.get("alleles") or []:
                spdi = (allele.get("allele") or {}).get("spdi") or {}
                seq_id = spdi.get("seq_id") or seq_id
                if spdi.get("position") is not None and pos0 is None:
                    pos0 = int(spdi.get("position"))
                deleted = spdi.get("deleted_sequence") or ""
                inserted = spdi.get("inserted_sequence") or ""
                if deleted != "" and ref == "":
                    ref = deleted
                if inserted != "" and inserted != deleted and inserted not in alts:
                    alts.append(inserted)
            head = seq_id.split(".")[0]
            if not head.startswith("NC_0000") or pos0 is None:
                continue
            num = int(head.replace("NC_", ""))
            chrom = "X" if num == 23 else "Y" if num == 24 else str(num) if 1 <= num <= 22 else ""
            if chrom == "":
                continue
            pos = str(pos0 + 1)
            alt = ",".join(alts)
            break
    if current != old_rs:
        rename[old_rs] = current
        message = "renamed: " + old_rs + " -> " + current
        if build_note != "":
            message += " (dbSNP build " + build_note + ")"
        if extra_note != "":
            message += ". " + extra_note
        print(message, flush=True)
    snp_info[old_rs] = [current, chrom, pos, ref, alt, " -> ".join(chain), build_note, extra_note, current != old_rs]

cache_out = open(cache_file, "w", encoding="utf-8")
json.dump(cache, cache_out)
cache_out.close()

wanted_ids = {}
wanted_pos = {}
for old_rs in snp_order:
    wanted_ids[snp_info[old_rs][0]] = 1
    if snp_info[old_rs][1] != "" and snp_info[old_rs][2] != "":
        wanted_pos[snp_info[old_rs][1] + ":" + snp_info[old_rs][2]] = 1

print("scanning GRCh38 pvar...", flush=True)
id_hits = {}
for key in wanted_ids:
    id_hits[key] = []
pos_hits = {}
pvar = open(pvar_file, "rb")
n_line = 0
for bline in pvar:
    n_line += 1
    if n_line % 5000000 == 0:
        print("  " + str(n_line) + " lines", flush=True)
    if bline.startswith(b"#"):
        continue
    p1 = bline.find(b"\t")
    p2 = bline.find(b"\t", p1 + 1)
    p3 = bline.find(b"\t", p2 + 1)
    if p3 < 0:
        continue
    snp_id = bline[p2 + 1:p3].decode("ascii")
    chrom = bline[:p1].decode("ascii")
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    pos = bline[p1 + 1:p2].decode("ascii")
    pos_key = chrom + ":" + pos
    if snp_id not in id_hits and pos_key not in wanted_pos:
        continue
    p4 = bline.find(b"\t", p3 + 1)
    p5 = bline.find(b"\t", p4 + 1)
    rec = [snp_id, chrom, pos, bline[p3 + 1:p4].decode("ascii"), bline[p4 + 1:p5].decode("ascii")]
    if snp_id in id_hits:
        id_hits[snp_id].append(rec)
    if pos_key in wanted_pos:
        if pos_key not in pos_hits:
            pos_hits[pos_key] = []
        pos_hits[pos_key].append(rec)
pvar.close()
print("pvar lines read: " + str(n_line))

plan = []
extract_ids = {}
for old_rs in snp_order:
    current = snp_info[old_rs][0]
    id_list = id_hits.get(current, [])
    if len(id_list) > 0:
        plan.append([old_rs, "id", id_list])
        for rec in id_list:
            extract_ids[rec[0]] = 1
        continue
    pos_key = snp_info[old_rs][1] + ":" + snp_info[old_rs][2]
    pos_list = pos_hits.get(pos_key, []) if snp_info[old_rs][1] != "" else []
    if len(pos_list) > 0:
        plan.append([old_rs, "pos", pos_list])
        for rec in pos_list:
            if rec[0] != ".":
                extract_ids[rec[0]] = 1
        continue
    plan.append([old_rs, "missing", []])
print("by id: " + str(len([x for x in plan if x[1] == "id"])))
print("by position: " + str(len([x for x in plan if x[1] == "pos"])))
print("missing: " + str(len([x for x in plan if x[1] == "missing"])))

id_path = os.path.join(work_dir, "extract_ids.txt")
id_out = open(id_path, "w", encoding="utf-8")
for snp_id in extract_ids:
    id_out.write(snp_id + "\n")
id_out.close()
print("exporting VCF with plink2...", flush=True)
result = subprocess.run([plink2, "--pgen", pgen_file, "--pvar", pvar_file, "--psam", psam_file, "--extract", id_path, "--export", "vcf", "--out", vcf_prefix])
if result.returncode != 0:
    raise SystemExit("plink2 export failed, exit code " + str(result.returncode))
print("vcf: " + vcf_prefix + ".vcf")

log = open(rename_log, "w", encoding="utf-8")
log.write("old_id\tcurrent_id\tchain\n")
n_rename = 0
for old_rs in snp_order:
    if snp_info[old_rs][8]:
        n_rename += 1
        log.write(old_rs + "\t" + snp_info[old_rs][0] + "\t" + snp_info[old_rs][5] + "\n")
log.write("renamed: " + str(n_rename) + "\n")
log.close()

renamed_out = open(renamed_mh, "w", encoding="utf-8")
for name, index_snp, info_line, snps in groups:
    info_parts = info_line.split()
    for k in range(len(info_parts)):
        star = "*" if info_parts[k].startswith("*") else ""
        token = info_parts[k].lstrip("*")
        if token in rename:
            info_parts[k] = star + rename[token]
    new_snps = [rename.get(snp, snp) for snp in snps]
    renamed_out.write(">" + name + "\n" + "\t".join(info_parts) + "\n" + "\t".join(new_snps) + "\n")
renamed_out.close()

way_text = {"id": "by_id", "pos": "by_position_review", "missing": "not_found"}
status = open(status_file, "w", encoding="utf-8-sig")
status.write("old_id\tcurrent_id\trenamed\tsource\tchrom\tgrch38_pos\tids_in_file\tref\talt\tnote\n")
missing_lines = []
for old_rs, how, records in plan:
    current = snp_info[old_rs][0]
    if len(records) > 0:
        chrom, pos = records[0][1], records[0][2]
        file_ids, alts = [], []
        for rec in records:
            if rec[0] not in file_ids:
                file_ids.append(rec[0])
            for one_alt in rec[4].split(","):
                if one_alt not in alts:
                    alts.append(one_alt)
        ref, alt, file_id_text = records[0][3], ",".join(alts), ",".join(file_ids)
    else:
        chrom, pos, ref, alt, file_id_text = snp_info[old_rs][1], snp_info[old_rs][2], snp_info[old_rs][3], snp_info[old_rs][4], ""
    note = ""
    if how == "pos":
        note = "current rsID absent; another record is at this position"
    elif how == "missing":
        note = snp_info[old_rs][7]
        if chrom != "" and pos != "":
            missing_lines.append("chr" + chrom + ":" + pos + "\t" + old_rs + "\t" + current)
        else:
            missing_lines.append("no_grch38_coord\t" + old_rs + "\t" + current)
    status.write("\t".join([old_rs, current, "yes" if snp_info[old_rs][8] else "no", way_text[how], chrom, pos, file_id_text, ref, alt, note]) + "\n")
status.close()

missing_out = open(missing_file, "w", encoding="utf-8")
missing_out.write("grch38_pos\told_id\tcurrent_id\n")
for line in missing_lines:
    missing_out.write(line + "\n")
missing_out.close()

print("renamed: " + str(n_rename))
print("vcf records requested by id: " + str(len(extract_ids)))
print("still missing: " + str(len(missing_lines)))
print("renamed MH list: " + renamed_mh)
print("missing chr:pos list: " + missing_file)
