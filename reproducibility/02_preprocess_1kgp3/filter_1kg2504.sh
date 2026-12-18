#!/usr/bin/env bash
set -euo pipefail

# Input: 1000 Genomes phase 3, 2504 samples.
input_pgen="../data/plink2_1000G_phase3_build37/all_phase3.pgen.zst"
input_pvar="../data/plink2_1000G_phase3_build37/all_phase3.pvar.zst"
input_psam="../data/plink2_1000G_phase3_build37/phase3_corrected.psam"

# Decompress the genotype file.
plink2 --zst-decompress "${input_pgen}" "all_phase3.pgen"

# Decompress the variant file.
plink2 --zst-decompress "${input_pvar}" "all_phase3.pvar"

# Copy the sample file to the same prefix used by the pgen and pvar.
cp "${input_psam}" "all_phase3.psam"

# Keep autosomes, keep A/C/G/T SNVs, and drop sites with more than 2 alleles.
plink2 --threads 20 --pfile "all_phase3" --autosome --snps-only just-acgt --max-alleles 2 --make-pgen --out "all_phase3_autosome_snv"

# Rename duplicate variant IDs and write the exclude list.
python dedup_variant_id.py

# Drop split multiallelic sites and extra identical copies.
plink2 --threads 20 --pgen "all_phase3_autosome_snv.pgen" --pvar "all_phase3_autosome_snv_dedupID.pvar" --psam "all_phase3_autosome_snv.psam" --exclude "all_phase3_autosome_snv_exclude.txt" --make-pgen --out "all_phase3_autosome_snv_clean"

# Convert the filtered A/C/G/T SNVs to PLINK 1 binary files.
plink2 --threads 20 --pfile "all_phase3_autosome_snv_clean" --make-bed --out "all_phase3_autosome_snv_clean_plink1"
