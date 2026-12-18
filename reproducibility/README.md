# MHfinder Study Reproducibility Workflows (`v1.0.0`)

This directory contains the end-to-end analysis, leakage-free evaluation, baseline benchmarking, parameter sensitivity, marker-loss simulation, kinship stratification, and runtime benchmark workflows used in the MHfinder manuscript (*BMC Bioinformatics*).

> **Scope note:** This directory focuses strictly on core numerical reproducibility (data preprocessing, marker discovery, leakage-free cross-validation, algorithmic baselines, sensitivity analyses, expanded-cohort validation, and computational benchmarks). Custom manuscript figure-styling scripts, online database annotation fetchers, and Excel formatting utilities are intentionally omitted; general-purpose PCA, Manhattan/Q–Q, genomic inflation (`lambda_GC`), and summary utilities are included directly in the main MHfinder package under `extra/`.

---

## 1. Software Environment

All workflows assume a single unified Conda environment named **`mhfinder`** (see `environment.txt` for the exact tested package versions):

```bash
conda create -n mhfinder python=3.9 -y
conda activate mhfinder

# Install MHfinder and optional analysis dependencies from the repository root
pip install -e ".[analysis]"

# Optional packages required by specific reproducibility scripts:
# - pgenlib : used in 08_five_fold_eval_maxIn/calc_candidate_In_Ae.py
# - psutil  : used in 03_full_cohort_and_benchmark/run_core_benchmark*.py
# - bcftools: used in 15_eval_698_48MH and 16_eval_698_chen_zhu for 1KGP 30x raw VCF recovery
pip install psutil pgenlib
```

Required external binaries on `PATH`:
- `plink` (PLINK v1.9.0-b.7.8)
- `plink2` (PLINK v2.0.0-a.7; can also be overridden via `export PLINK2=/path/to/plink2`)
- `Rscript` (R 4.5.1 with R packages `haplo.stats`, `adegenet`, `ggplot2`, `optparse`)
- `bcftools` (optional, for querying remote 1KGP 30x raw VCFs in steps 15–16; override via `export BCFTOOLS=/path/to/bcftools`)

---

## 2. External Public Input Data

Large genotype datasets are not tracked in Git. Download the public 1000 Genomes files into `reproducibility/data/` (or symlink them) with the following layout:

```text
reproducibility/
└── data/
    ├── plink2_1000G_phase3_build37/
    │   ├── all_phase3.pgen.zst
    │   ├── all_phase3.pvar.zst
    │   └── phase3_corrected.psam
    └── 1000g.3202sample.GRCh38.contig.plink/
        ├── all_hg38.pgen
        ├── all_hg38_rs.pvar.zst   # also decompress to all_hg38_rs.pvar for steps 15–16
        └── hg38_corrected.psam
```

Metadata files (place in the corresponding step directory before running):
1. `01_assign_5fold/integrated_call_samples_v3.20130502.ALL.panel`
   - Source: IGSR 1000 Genomes Project Phase 3 (`ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel`).
2. `14_kinship_3202/20130606_g1k_3202_samples_ped_population.txt`
   - Source: IGSR 1000 Genomes 30x high-coverage collection (`ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt`).
3. Pre-converted PLINK 2 files for 1KGP Phase 3 (GRCh37) and 3,202 high-coverage (GRCh38):
   - Source: Official PLINK 2 Resources page (`https://www.cog-genomics.org/plink/2.0/resources`).

---

## 3. End-to-End Execution Order and I/O Map

Run each step from inside its numbered directory (`cd <step_dir>`). Every step reads only from `../data/` and earlier steps (`< N`).

| Step Directory | Purpose | Key Inputs | Key Outputs | Manuscript Mapping |
| :--- | :--- | :--- | :--- | :--- |
| `01_assign_5fold/` | Stratified 5-fold CV split across 26 subpopulations (`seed=1234`) | `integrated_call_samples_v3.20130502.ALL.panel` | `integrated_call_samples_v3.20130502.ALL.with_fold.tsv`, `sample_Info.tsv` | Data S1 |
| `02_preprocess_1kgp3/` | PLINK 2 autosomal biallelic ACGT QC, split-multiallelic deduplication, PLINK 1 conversion | `../data/plink2_1000G_phase3_build37/*` | `all_phase3_autosome_snv_clean.{pgen,pvar,psam}`, `all_phase3_autosome_snv_clean_plink1.{bed,bim,fam}` | Methods / Note 1.6 |
| `03_full_cohort_and_benchmark/` | Full 2,504-sample 48-MH discovery + chromosome & sample-size runtime/memory benchmarks | `../02_preprocess_1kgp3/*`, `../01_assign_5fold/sample_Info.tsv` | `benchmark_runs/<ts>/03_selected_MHs.txt`, `benchmark_results.tsv` | Tables 1–2, Table S11, Note 8 |
| `04_split_5fold_plink/` | Partition Phase 3 PLINK 1 files into 5 outer train/test splits | `../01_assign_5fold/*`, `../02_preprocess_1kgp3/*` | `sample_Info.tsv`, `fold_{1..5}/*_{train,test}.{bed,bim,fam}` | Methods / Note 4 |
| `05_five_fold_scgwas/` | Leakage-free 5-fold MHfinder discovery (MAF, LD/cliques, SCGWAS strictly inside each training fold) | `../04_split_5fold_plink/fold_{1..5}/*` | `fold_{1..5}/{01_filtered_snps.snplist, 02_candidate_MHs.txt, 03_selected_MHs.txt}` | Data S3 |
| `06_five_fold_eval_scgwas/` | Independent train/test phasing, `CategoricalNB` OOF predictions & 95% CIs for SCGWAS MHs | `../04_split_5fold_plink/*`, `../05_five_fold_scgwas/*` | `fold_{1..5}/{train,test}_MH_genotypes.tsv`, pooled 2,504 OOF metrics | Figure 4, Table 3, Data S5 |
| `07_five_fold_eval_index_snps/` | Matched-size leakage-free baseline: SCGWAS index SNPs alone | `../04_split_5fold_plink/*`, `../05_five_fold_scgwas/*` | Pooled 2,504 OOF index-SNP predictions & metrics | Figure 4, Table 3, Data S5 |
| `08_five_fold_eval_maxIn/` | Matched-size leakage-free baseline: greedy non-overlapping Max-In MHs (mean Ae ≥ 3.0) | `../02_preprocess_1kgp3/*`, `../04_split_5fold_plink/*`, `../05_five_fold_scgwas/*` | Per-fold Max-In panels & pooled OOF metrics | Figure 4, Table 3, Data S4–S5 |
| `09_five_fold_eval_unconditional/` | Matched-size leakage-free baseline: unconditional GWAS MHs (±150 bp exclusion, mean Ae ≥ 3.0) | `../04_split_5fold_plink/*`, `../05_five_fold_scgwas/*` | Per-fold unconditional panels & pooled OOF metrics | Figure 4, Table 3, Data S4–S5 |
| `10_five_fold_eval_chen_zhu/` | Harmonized 5-fold evaluation of published Chen (10 MHs) and Zhu (13 MHs) panels | `../04_split_5fold_plink/*`, `Chen-10-MH-panel.txt`, `Zhu-13-MH-panel.txt` | Per-fold & pooled 2,504 OOF metrics | Figure 6, Table S4, Data S5 |
| `11_fold1_parameter_sensitivity/` | Fold 1 9-setting sensitivity sweep across MAF (`0.1/0.05/0.01`), r² (`1.0/0.8/0.5/0.2`), and mean Ae (`none/2/3/4`) | `../04_split_5fold_plink/fold_1/*`, `../05_five_fold_scgwas/fold_1/*` | `fold_1/<setting>/03_selected_MHs.txt` & evaluation metrics | Figure S1, Table S7, Data S6 |
| `12_fold1_marker_loss/` | Fold 1 marker-loss simulation across 3 seeds (`1234`, `567`, `890`), convergence check, and sampled-min 13/10-MH extraction | `../06_five_fold_eval_scgwas/fold_1/*`, `../04_split_5fold_plink/sample_Info.tsv` | `random_kept_test_seed_{1234,567,890}/`, stability tables, `min_ACC_13_and_10/` | Figures 5–6, Tables S3–S4 |
| `13_fold1_subcontinental/` | Exploratory within-continent subpopulation classification in AMR & EUR using the Fold 1 continental 44-MH panel | `../01_assign_5fold/*`, `../06_five_fold_eval_scgwas/fold_1/*` | `test_{AMR,EUR}_predictions*` & metrics | Figure S3, Table S10A–B |
| `14_kinship_3202/` | Genome-wide KING-robust kinship across 3,202 samples (`kinship >= 0.0221` 4th-degree cutoff) | `../data/1000g.3202sample.GRCh38.contig.plink/*`, `../01_assign_5fold/*` | `kgp3202_king_all.kin0`, `698_samples_with_4th_kinship_to_2504.txt`, `698_to_2504_4th_kinship_pairs.tsv` | Data S2, Note 6.1 |
| `15_eval_698_48MH/` | GRCh38 extraction, variant availability audit, phasing, and 79-unrelated / 619-related validation (ALFA-imputed, 3-SNP-deleted, complete-loci 46 MHs) | `../02_preprocess_1kgp3/*`, `../03_full_cohort_and_benchmark/*`, `../14_kinship_3202/*`, `../data/1000g.3202sample.GRCh38.contig.plink/*` | `selected_48MHs_{impute3SNP,del3SNP,del2MH}_{79,619}_*`, `MH_site_integrity_summary.xlsx` | Figure S2, Table S5, Data S7A |
| `16_eval_698_chen_zhu/` | GRCh38 extraction, site audit, and 79/619 validation for harmonized Chen (10 MHs) and Zhu (13 MHs) panels | `../02_preprocess_1kgp3/*`, `../14_kinship_3202/*`, `../15_eval_698_48MH/*`, `Chen-10-MH-panel.txt`, `Zhu-13-MH-panel.txt` | `{Chen,Zhu}_{79,619}_*`, site integrity tables | Figure S2, Table S5, Data S7B–C |
| `17_marker_loss_698/` | Marker-loss simulation (`seed=1234`) on complete-loci 46 MHs in 79 & 619 strata + Chen/Zhu empirical percentiles | `../15_eval_698_48MH/*`, `../16_eval_698_chen_zhu/*` | `random_kept_{79,619}_seed_1234/`, `Chen_Zhu_quantile_in_random_kept.xlsx` | Figure 7, Table S6 |

---

## 4. Step-by-Step Command Reference

```bash
conda activate mhfinder

# Step 01: Stratified 5-fold split + 2,504 sample_Info.tsv
(cd 01_assign_5fold && python split_1kg_phase3_5fold.py)

# Step 02: Preprocess official PLINK 2 1KGP3 files -> clean autosomal biallelic PLINK 1 files
(cd 02_preprocess_1kgp3 && bash filter_1kg2504.sh)

# Step 03: Full-cohort 2,504 discovery & scaling benchmarks
(cd 03_full_cohort_and_benchmark && python run_core_benchmark.py)
# Optional scaling benchmarks:
# (cd 03_full_cohort_and_benchmark && python extract_chr_plink.py && python run_core_benchmark_chr22.py)  # plus chr15, chr6, chr1
# (cd 03_full_cohort_and_benchmark && python sample_autosome_by_n.py && python run_core_benchmark_500.py)  # plus 1000, 1500, 2000

# Step 04: Split clean PLINK 1 files into 5 outer folds
(cd 04_split_5fold_plink && python split_plink_5fold.py)

# Step 05: Leakage-free 5-fold SCGWAS discovery
(cd 05_five_fold_scgwas && bash run_5fold.sh && bash run_organize_MHs_info.sh && python merge_organized_MHs_info.py)

# Step 06: 5-fold SCGWAS MH evaluation
(cd 06_five_fold_eval_scgwas && bash run_5fold.sh && bash Get_matrics_of_each_fold.sh && bash merge_and_evaluate.sh)

# Step 07: 5-fold SCGWAS index-SNP baseline
(cd 07_five_fold_eval_index_snps && python Get_index_SNPs_from_5_fold.py && bash Extract_genotype_of_index_SNPs_train_and_test.sh && python Validation_of_index_SNPs_5_fold.py && bash merge_and_evaluate.sh)

# Step 08: 5-fold Max-In baseline
(cd 08_five_fold_eval_maxIn && python calc_candidate_In_Ae.py && python Get_MHs_maxIn_Ae_3.py && bash run_5fold.sh && bash Get_matrics_of_each_fold.sh && bash merge_and_evaluate.sh)

# Step 09: 5-fold Unconditional GWAS baseline
(cd 09_five_fold_eval_unconditional && python select_unconditional_mhs.py && bash run_5fold.sh && bash Get_matrics_of_each_fold.sh && bash merge_and_evaluate.sh)

# Step 10: 5-fold Chen (10 MHs) & Zhu (13 MHs) harmonized evaluation
(cd 10_five_fold_eval_chen_zhu && bash run_5fold_Chen10.sh && bash Get_matrics_of_each_fold_Chen10.sh && bash merge_and_evaluate_Chen10.sh)
(cd 10_five_fold_eval_chen_zhu && bash run_5fold_Zhu13.sh && bash Get_matrics_of_each_fold_Zhu13.sh && bash merge_and_evaluate_Zhu13.sh)

# Step 11: Fold 1 parameter sensitivity (9 configurations)
(cd 11_fold1_parameter_sensitivity && bash run_front.sh && bash run_screen.sh && python count_step_sizes.py && bash run_organize_MHs_info.sh && bash run_screen_parameters_validation_fold1.sh && bash run_screen_parameters_evaluation_fold1.sh)

# Step 12: Fold 1 marker-loss simulation (3 seeds), stability, and sampled-minimum 13/10-MH extraction
(cd 12_fold1_marker_loss && bash run.sh && python Extract_min_ACC_13MH_and_10MH.py && bash run_min_ACC_13_and_10_evaluation_cli.sh)

# Step 13: Fold 1 exploratory subcontinental evaluation (AMR & EUR, continental 44-MH panel)
(cd 13_fold1_subcontinental && bash run_continental_44MH_AMR_EUR.sh)

# Step 14: Genome-wide KING kinship stratification across 3,202 samples
(cd 14_kinship_3202 && bash run_kinship_3202.sh && python extract_698_samples.py && python Get_4th_kinship_698_to_2504.py)

# Step 15: Expanded 698-sample validation of 48-MH / complete-loci 46-MH panels
(cd 15_eval_698_48MH && python fetch_mh_grch38_genotypes.py && python make_mh_ped.py && python make_mh_absent_sets.py && python split_mh_ped_by_kinship.py && python make_sample_info.py && bash merge_sample_info.sh && bash run_mh_phasing.sh && bash run_phasing_all_2504.sh && bash run_validation_metrics.sh && python 03.Get_site_integrity_summary.py)

# Step 16: Expanded 698-sample validation of Chen (10 MHs) & Zhu (13 MHs)
(cd 16_eval_698_chen_zhu && python fetch_panel_grch38_genotypes.py && python make_panel_ped.py && python split_panel_ped_by_kinship.py && python make_sample_info.py && bash merge_sample_info.sh && bash run_mh_phasing.sh && bash run_phasing_all_2504.sh && bash run_validation_metrics.sh && python 03.Get_site_integrity_summary.py)

# Step 17: Expanded 698-sample marker-loss simulation (complete-loci 46 MHs) & Chen/Zhu percentiles
(cd 17_marker_loss_698 && bash run_698_marker_loss.sh)
```

---

## 5. Random Seeds

- **Primary seed (`1234`)**: used for 26-subpopulation stratified 5-fold splitting (`01_assign_5fold`), 2,000-replicate stratified bootstrap 95% CIs (`Evaluation_metrics_ci`), and marker-loss simulations on both Fold 1 (`12_fold1_marker_loss`) and the 698-sample expanded cohort (`17_marker_loss_698`).
- **Additional stability seeds (`567`, `890`)**: evaluated in `12_fold1_marker_loss` to verify sampling stability of the Fold 1 marker-loss distribution.
- **Benchmark sample-size subsampling seed (`1`)**: used in `03_full_cohort_and_benchmark/sample_autosome_by_n.py` to generate nested stratified subsets of 500, 1,000, 1,500, and 2,000 individuals.
