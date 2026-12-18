# -*- coding: utf-8 -*-
# Check Chen and Zhu panel SNPs against the GRCh38 plink files.
# dbSNP is queried for merges and GRCh38 coordinates. Presence is tested by
# rsID, then by position. Sites still missing are pulled from the 1KGP raw VCF.

import json
import os
import shutil
import subprocess
import time

base_dir = os.path.dirname(os.path.abspath(__file__))
panels = [["Chen", "Chen-10-MH-panel.txt"], ["Zhu", "Zhu-13-MH-panel.txt"]]
grch38_dir = os.path.normpath(os.path.join(base_dir, "..", "data", "1000g.3202sample.GRCh38.contig.plink"))
pgen_file = os.path.join(grch38_dir, "all_hg38.pgen")
pvar_file = os.path.join(grch38_dir, "all_hg38_rs.pvar")
psam_file = os.path.join(grch38_dir, "hg38_corrected.psam")
work_dir = os.path.join(base_dir, "grch38_gt_work")
cache_file = os.path.join(base_dir, "dbsnp_merge_cache.json")
old_cache = os.path.normpath(os.path.join(base_dir, "..", "15_eval_698_48MH", "dbsnp_merge_cache.json"))
raw_dir = os.path.join(base_dir, "raw_vcf_recovered")
raw_url_prefix = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_"
plink2 = os.environ.get("PLINK2", "plink2")
bcftools = os.environ.get("BCFTOOLS") or shutil.which("bcftools") or ""
bcftools_dir = os.path.dirname(bcftools) if bcftools else ""
if not os.path.exists(work_dir):
    os.makedirs(work_dir)
if not os.path.exists(raw_dir):
    os.makedirs(raw_dir)

panel_groups = {}
snp_order = []
seen_snp = {}
for prefix, filename in panels:
    src = open(os.path.join(base_dir, filename), "r", encoding="utf-8")
    text_lines = [line.rstrip("\n") for line in src if line.strip() != ""]
    src.close()
    groups = []
    i = 0
    while i + 1 < len(text_lines):
        if not text_lines[i].startswith(">"):
            i += 1
            continue
        name = text_lines[i][1:]
        snps = []
        for token in text_lines[i + 1].split():
            if token not in snps:
                snps.append(token)
            if token not in seen_snp:
                seen_snp[token] = 1
                snp_order.append(token)
        groups.append([name, snps])
        i += 2
    panel_groups[prefix] = groups
    print(prefix + " groups: " + str(len(groups)), flush=True)
print("unique SNPs: " + str(len(snp_order)), flush=True)

cache = {}
if os.path.exists(cache_file):
    cache_in = open(cache_file, "r", encoding="utf-8")
    cache = json.load(cache_in)
    cache_in.close()
elif os.path.exists(old_cache):
    cache_in = open(old_cache, "r", encoding="utf-8")
    cache = json.load(cache_in)
    cache_in.close()
    print("loaded earlier dbSNP cache: " + str(len(cache)), flush=True)

snp_info = {}
n_new = 0
for old_rs in snp_order:
    number = old_rs[2:] if old_rs.startswith("rs") else old_rs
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
                try:
                    data = json.loads(raw)
                except json.JSONDecodeError:
                    data = None
                    time.sleep(2)
                    continue
                cache[number] = data
                n_new += 1
                time.sleep(0.35)
            if n_new > 0 and n_new % 15 == 0:
                cache_out = open(cache_file, "w", encoding="utf-8")
                json.dump(cache, cache_out)
                cache_out.close()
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
print("dbSNP done", flush=True)

id_path = os.path.join(work_dir, "extract_ids.txt")
id_seen = {}
id_out = open(id_path, "w", encoding="utf-8")
for old_rs in snp_order:
    current = snp_info[old_rs][0]
    if current != "" and current not in id_seen:
        id_seen[current] = 1
        id_out.write(current + "\n")
id_out.close()

print("scanning GRCh38 pvar by rsID...", flush=True)
by_id_prefix = os.path.join(work_dir, "by_id")
result = subprocess.run([plink2, "--pvar", pvar_file, "--extract", id_path, "--make-just-pvar", "--out", by_id_prefix])
if result.returncode != 0:
    raise SystemExit("plink2 id scan failed, exit code " + str(result.returncode))

id_hits = {}
for key in id_seen:
    id_hits[key] = []
by_id_pvar = by_id_prefix + ".pvar"
pvar = open(by_id_pvar, "r", encoding="utf-8", errors="replace")
for line in pvar:
    if line.startswith("#"):
        continue
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 5:
        continue
    chrom = parts[0][3:] if parts[0].startswith("chr") else parts[0]
    rec = [parts[2], chrom, parts[1], parts[3], parts[4]]
    if parts[2] in id_hits:
        id_hits[parts[2]].append(rec)
pvar.close()

pos_hits = {}
need_pos = []
for old_rs in snp_order:
    if len(id_hits.get(snp_info[old_rs][0], [])) > 0:
        continue
    if snp_info[old_rs][1] != "" and snp_info[old_rs][2] != "":
        need_pos.append(old_rs)
print("not found by rsID: " + str(len([old_rs for old_rs in snp_order if len(id_hits.get(snp_info[old_rs][0], [])) == 0])), flush=True)

if len(need_pos) > 0:
    bed_path = os.path.join(work_dir, "missing_positions.bed")
    bed = open(bed_path, "w", encoding="utf-8")
    for old_rs in need_pos:
        chrom = snp_info[old_rs][1]
        pos = snp_info[old_rs][2]
        bed.write(chrom + "\t" + pos + "\t" + pos + "\n")
        if not chrom.startswith("chr"):
            bed.write("chr" + chrom + "\t" + pos + "\t" + pos + "\n")
    bed.close()
    print("scanning GRCh38 pvar by position...", flush=True)
    by_pos_prefix = os.path.join(work_dir, "by_pos")
    result = subprocess.run([plink2, "--pvar", pvar_file, "--extract", "bed1", bed_path, "--make-just-pvar", "--out", by_pos_prefix])
    if result.returncode != 0:
        log_path = by_pos_prefix + ".log"
        log_text = ""
        if os.path.exists(log_path):
            log_in = open(log_path, "r", encoding="utf-8", errors="replace")
            log_text = log_in.read()
            log_in.close()
        if "No variants remaining" not in log_text:
            raise SystemExit("plink2 position scan failed, exit code " + str(result.returncode))
        print("no variant at those positions in the phased pvar", flush=True)
    else:
        pvar = open(by_pos_prefix + ".pvar", "r", encoding="utf-8", errors="replace")
        for line in pvar:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom = parts[0][3:] if parts[0].startswith("chr") else parts[0]
            pos_key = chrom + ":" + parts[1]
            rec = [parts[2], chrom, parts[1], parts[3], parts[4]]
            if pos_key not in pos_hits:
                pos_hits[pos_key] = []
            pos_hits[pos_key].append(rec)
        pvar.close()

plan = {}
extract_ids = {}
for prefix, filename in panels:
    plan[prefix] = []
    seen_in_panel = {}
    for name, snps in panel_groups[prefix]:
        for old_rs in snps:
            if old_rs in seen_in_panel:
                continue
            seen_in_panel[old_rs] = 1
            current = snp_info[old_rs][0]
            id_list = id_hits.get(current, [])
            if len(id_list) > 0:
                how, records = "id", id_list
            else:
                pos_key = snp_info[old_rs][1] + ":" + snp_info[old_rs][2]
                pos_list = pos_hits.get(pos_key, []) if snp_info[old_rs][1] != "" else []
                dref = snp_info[old_rs][3]
                dalts = [a for a in snp_info[old_rs][4].split(",") if a != ""]
                matched = []
                others = []
                for rec in pos_list:
                    falts = rec[4].split(",")
                    if dref != "" and rec[3] == dref and any(a in falts for a in dalts):
                        matched.append(rec)
                    else:
                        others.append(rec)
                if len(matched) > 0:
                    how, records = "pos", matched
                else:
                    how, records = "missing", []
                    if len(others) > 0:
                        bits = []
                        for rec in others:
                            bits.append(rec[0] + " " + rec[3] + ">" + rec[4])
                        extra = "phased file has a different variant at this position: " + "; ".join(bits)
                        if snp_info[old_rs][7] == "":
                            snp_info[old_rs][7] = extra
                        else:
                            snp_info[old_rs][7] = snp_info[old_rs][7] + "; " + extra
            for rec in records:
                if rec[0] != "." and rec[0] != "":
                    extract_ids[rec[0]] = 1
            plan[prefix].append([old_rs, how, records])

found_path = os.path.join(work_dir, "found_ids.txt")
found_out = open(found_path, "w", encoding="utf-8")
for snp_id in extract_ids:
    found_out.write(snp_id + "\n")
found_out.close()

union_prefix = os.path.join(work_dir, "all_panels_grch38_genotypes")
header = []
records_by_id = {}
if len(extract_ids) > 0:
    print("exporting VCF with plink2...", flush=True)
    result = subprocess.run([plink2, "--pgen", pgen_file, "--pvar", pvar_file, "--psam", psam_file, "--extract", found_path, "--export", "vcf", "--out", union_prefix])
    if result.returncode != 0:
        raise SystemExit("plink2 export failed, exit code " + str(result.returncode))
    vcf_in = open(union_prefix + ".vcf", "r", encoding="utf-8", errors="replace")
    for line in vcf_in:
        if line.startswith("#"):
            header.append(line)
            continue
        snp_id = line.split("\t")[2]
        if snp_id not in records_by_id:
            records_by_id[snp_id] = []
        records_by_id[snp_id].append(line)
    vcf_in.close()

way_text = {"id": "by_id", "pos": "by_position_review", "missing": "not_found"}
panel_missing = {}
for prefix, filename in panels:
    n_id = len([row for row in plan[prefix] if row[1] == "id"])
    n_pos = len([row for row in plan[prefix] if row[1] == "pos"])
    n_miss = len([row for row in plan[prefix] if row[1] == "missing"])
    print(prefix + " by id: " + str(n_id) + ", by position: " + str(n_pos) + ", missing: " + str(n_miss), flush=True)

    renamed_path = os.path.join(base_dir, filename.replace(".txt", "_renamed.txt"))
    renamed_out = open(renamed_path, "w", encoding="utf-8")
    for name, snps in panel_groups[prefix]:
        new_snps = [snp_info[snp][0] for snp in snps]
        renamed_out.write(">" + name + "\n\n" + "\t".join(new_snps) + "\n")
    renamed_out.close()

    log = open(os.path.join(base_dir, prefix + "_dbsnp_rename_log.txt"), "w", encoding="utf-8")
    log.write("old_id\tcurrent_id\tchain\n")
    n_log = 0
    seen_log = {}
    for old_rs, how, records in plan[prefix]:
        if snp_info[old_rs][8] and old_rs not in seen_log:
            seen_log[old_rs] = 1
            n_log += 1
            log.write(old_rs + "\t" + snp_info[old_rs][0] + "\t" + snp_info[old_rs][5] + "\n")
    log.write("renamed: " + str(n_log) + "\n")
    log.close()

    status = open(os.path.join(base_dir, prefix + "_grch38_snp_status.tsv"), "w", encoding="utf-8-sig")
    status.write("old_id\tcurrent_id\trenamed\tsource\tchrom\tgrch38_pos\tids_in_file\tref\talt\tnote\n")
    missing_lines = []
    panel_missing[prefix] = []
    vcf_ids = {}
    for old_rs, how, records in plan[prefix]:
        current = snp_info[old_rs][0]
        if len(records) > 0:
            chrom, pos = records[0][1], records[0][2]
            file_ids, alts = [], []
            for rec in records:
                if rec[0] not in file_ids:
                    file_ids.append(rec[0])
                if rec[0] != "." and rec[0] != "":
                    vcf_ids[rec[0]] = 1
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
            panel_missing[prefix].append([old_rs, current, chrom, pos])
            if chrom != "" and pos != "":
                missing_lines.append("chr" + chrom + ":" + pos + "\t" + old_rs + "\t" + current)
            else:
                missing_lines.append("no_grch38_coord\t" + old_rs + "\t" + current)
        status.write("\t".join([old_rs, current, "yes" if snp_info[old_rs][8] else "no", way_text[how], chrom, pos, file_id_text, ref, alt, note]) + "\n")
    status.close()

    missing_out = open(os.path.join(base_dir, prefix + "_grch38_not_found_chrpos.txt"), "w", encoding="utf-8")
    missing_out.write("grch38_pos\told_id\tcurrent_id\n")
    for line in missing_lines:
        missing_out.write(line + "\n")
    missing_out.close()

    vcf_path = os.path.join(base_dir, prefix + "_grch38_genotypes.vcf")
    vcf_out = open(vcf_path, "w", encoding="utf-8", newline="")
    for line in header:
        vcf_out.write(line)
    n_written = 0
    for snp_id in vcf_ids:
        for line in records_by_id.get(snp_id, []):
            vcf_out.write(line)
            n_written += 1
    vcf_out.close()
    print(prefix + " renamed: " + str(n_log) + ", vcf records: " + str(n_written) + ", still missing: " + str(len(missing_lines)), flush=True)

# Sites absent from the phased pvar are taken from the unfiltered 1KGP raw VCF.
need = {}
for prefix, filename in panels:
    for old_rs, current, chrom, pos in panel_missing[prefix]:
        if chrom == "" or pos == "":
            continue
        chr_name = "chr" + chrom
        if chr_name not in need:
            need[chr_name] = {}
        if pos not in need[chr_name]:
            need[chr_name][pos] = []
        need[chr_name][pos].append([prefix, old_rs, current])

raw_found = {}
bcf_env = os.environ.copy()
if bcftools and bcftools_dir:
    bcf_env["PATH"] = bcftools_dir + os.pathsep + bcf_env.get("PATH", "")
    ca_bundle = os.path.join(bcftools_dir, "ca-bundle.crt")
    if os.path.exists(ca_bundle):
        bcf_env["CURL_CA_BUNDLE"] = ca_bundle
        bcf_env["SSL_CERT_FILE"] = ca_bundle

chr_exact = {}
if len(need) == 0:
    print("every SNP was in the phased GRCh38 file", flush=True)
elif not bcftools:
    print("bcftools not found, raw VCF was not queried", flush=True)
else:
    chr_order = []
    for chr_name in need:
        body = chr_name[3:]
        if body.isdigit():
            chr_order.append([int(body), chr_name])
        elif body == "X":
            chr_order.append([23, chr_name])
        elif body == "Y":
            chr_order.append([24, chr_name])
        else:
            chr_order.append([100, chr_name])
    chr_order.sort()
    for rank, chr_name in chr_order:
        positions = list(need[chr_name].keys())
        positions.sort(key=lambda item: int(item))
        region = ",".join([chr_name + ":" + pos for pos in positions])
        url = raw_url_prefix + chr_name + ".recalibrated_variants.vcf.gz"
        recovered = os.path.join(raw_dir, chr_name + "_recovered.vcf.gz")
        print("raw VCF " + chr_name + " " + str(len(positions)) + " positions", flush=True)
        result = subprocess.run([bcftools, "view", "-r", region, url, "-Oz", "-o", recovered], env=bcf_env)
        if result.returncode != 0 or not os.path.exists(recovered):
            print("bcftools failed for " + chr_name, flush=True)
            for pos in positions:
                raw_found[chr_name + ":" + pos] = ["", "", "", "", "", "", "bcftools failed"]
            continue
        query = subprocess.run([bcftools, "query", "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%FILTER\t%INFO/AC\t%INFO/AN\n", recovered], env=bcf_env, capture_output=True)
        text = query.stdout.decode("utf-8", errors="replace")
        got = {}
        got_ok = {}
        for line in text.splitlines():
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            if parts[1] not in need[chr_name]:
                continue
            ok = False
            falts = parts[4].split(",")
            for prefix, old_rs, current in need[chr_name][parts[1]]:
                dref = snp_info[old_rs][3]
                dalts = [a for a in snp_info[old_rs][4].split(",") if a != ""]
                if dref != "" and parts[3] == dref and any(a in falts for a in dalts):
                    ok = True
            if parts[1] not in got or (ok and not got_ok.get(parts[1], False)):
                got[parts[1]] = parts
                got_ok[parts[1]] = ok
        absent = [pos for pos in positions if pos not in got]
        near = {}
        if len(absent) > 0:
            windows = []
            for pos in absent:
                start = int(pos) - 50
                if start < 1:
                    start = 1
                windows.append(chr_name + ":" + str(start) + "-" + str(int(pos) + 50))
            window_query = subprocess.run([bcftools, "query", "-r", ",".join(windows), "-f", "%POS\t%REF\t%ALT\n", url], env=bcf_env, capture_output=True)
            window_text = window_query.stdout.decode("utf-8", errors="replace")
            neighbors = []
            for line in window_text.splitlines():
                parts = line.split("\t")
                if len(parts) >= 3:
                    neighbors.append(parts)
            for pos in absent:
                best = None
                best_dist = 999999
                for parts in neighbors:
                    dist = abs(int(parts[0]) - int(pos))
                    if dist == 0:
                        continue
                    if dist < best_dist:
                        best = parts
                        best_dist = dist
                if best is None:
                    near[pos] = "absent; no call within 50 bp"
                else:
                    alt_text = best[2]
                    if len(alt_text) > 40:
                        alt_text = alt_text[:40] + "..."
                    near[pos] = "absent; nearest " + best[1] + ">" + alt_text + " is " + chr_name + ":" + best[0]
        for pos in positions:
            key = chr_name + ":" + pos
            if pos in got:
                parts = got[pos]
                filt = parts[5]
                an_text = parts[7]
                note = "present"
                if filt != "PASS" and filt != ".":
                    note = "present; FILTER is not PASS"
                else:
                    an_value = -1
                    if an_text != "" and an_text != ".":
                        an_value = int(an_text.split(",")[0])
                    if an_value >= 0 and an_value < 6084:
                        note = "present; PASS but genotype missingness above 5 percent"
                    elif an_value >= 0:
                        note = "present; PASS and missingness at most 5 percent"
                raw_found[key] = [parts[2], parts[3], parts[4], filt, parts[6], an_text, note]
            else:
                raw_found[key] = ["", "", "", "", "", "", near.get(pos, "absent")]
        if len(got) > 0:
            expr = " || ".join(["POS=" + pos for pos in got])
            exact_path = os.path.join(raw_dir, chr_name + "_exact.vcf.gz")
            result = subprocess.run([bcftools, "view", "-i", expr, recovered, "-Oz", "-o", exact_path], env=bcf_env)
            if result.returncode == 0:
                chr_exact[chr_name] = exact_path

for prefix, filename in panels:
    summary = open(os.path.join(raw_dir, prefix + "_raw_site_summary.tsv"), "w", encoding="utf-8")
    summary.write("old_id\tcurrent_id\tchrom\tpos\tref\talt\tfilter\tac\tan\tnote\n")
    wanted_pos = {}
    for old_rs, current, chrom, pos in panel_missing[prefix]:
        if chrom == "" or pos == "":
            summary.write("\t".join([old_rs, current, "", "", "", "", "", "", "", "no GRCh38 coordinate from dbSNP"]) + "\n")
            continue
        chr_name = "chr" + chrom
        key = chr_name + ":" + pos
        hit = raw_found.get(key, ["", "", "", "", "", "", "not queried"])
        note = hit[6]
        dref = snp_info[old_rs][3]
        dalts = [a for a in snp_info[old_rs][4].split(",") if a != ""]
        falts = [a for a in hit[2].split(",") if a != ""]
        if note.startswith("present"):
            if dref != "" and hit[1] == dref and any(a in falts for a in dalts):
                note = note + "; dbSNP allele is in this record"
            else:
                shown = hit[2]
                if len(shown) > 60:
                    shown = shown[:60] + "..."
                note = "different variant at this position: " + hit[1] + ">" + shown + "; dbSNP allele is " + dref + ">" + ",".join(dalts)
        summary.write("\t".join([old_rs, current, chr_name, pos, hit[1], hit[2], hit[3], hit[4], hit[5], note]) + "\n")
        if "dbSNP allele is in this record" in note:
            if chr_name not in wanted_pos:
                wanted_pos[chr_name] = []
            already = False
            for item in wanted_pos[chr_name]:
                if item[0] == pos:
                    already = True
            if not already:
                wanted_pos[chr_name].append([pos, hit[1], hit[2]])
    summary.close()

    chr_rank = []
    for chr_name in wanted_pos:
        body = chr_name[3:]
        if body.isdigit():
            chr_rank.append([int(body), chr_name])
        elif body == "X":
            chr_rank.append([23, chr_name])
        elif body == "Y":
            chr_rank.append([24, chr_name])
        else:
            chr_rank.append([100, chr_name])
    chr_rank.sort()
    exact_files = []
    for rank, chr_name in chr_rank:
        if chr_name not in chr_exact:
            continue
        panel_chr = os.path.join(raw_dir, prefix + "_" + chr_name + "_exact.vcf.gz")
        bits = []
        for pos, ref, alt in wanted_pos[chr_name]:
            bits.append('(POS=' + pos + ' && REF="' + ref + '" && ALT="' + alt + '")')
        expr = " || ".join(bits)
        result = subprocess.run([bcftools, "view", "-i", expr, chr_exact[chr_name], "-Oz", "-o", panel_chr], env=bcf_env)
        if result.returncode == 0:
            exact_files.append(panel_chr)
    exact_out = os.path.join(raw_dir, prefix + "_raw_exact_sites.vcf.gz")
    if len(exact_files) == 1:
        if os.path.exists(exact_out):
            os.remove(exact_out)
        os.rename(exact_files[0], exact_out)
        print(prefix + " raw exact vcf: " + exact_out, flush=True)
    elif len(exact_files) > 1:
        if os.path.exists(exact_out):
            os.remove(exact_out)
        for one in exact_files:
            subprocess.run([bcftools, "index", "-f", one], env=bcf_env)
        result = subprocess.run([bcftools, "concat", "-a", "-Oz", "-o", exact_out] + exact_files, env=bcf_env)
        if result.returncode != 0:
            print(prefix + " bcftools concat failed", flush=True)
        else:
            print(prefix + " raw exact vcf: " + exact_out, flush=True)
    else:
        print(prefix + " raw VCF had no record with the dbSNP allele", flush=True)

print("finished", flush=True)
