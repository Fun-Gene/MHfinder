#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stepwise conditional GWAS screening functionality module
"""

import os
import pandas as pd
import numpy as np
from gc import collect
from .utils import read_table, run_plink_command, run_rscript_command

class SCGWASScreener:
    """Stepwise conditional GWAS screening class"""
    
    def _find_mhs(self, index_snp, mhs_list):
        """Find all MHs containing indexSNP"""
        selected_mhs = []
        for element in mhs_list:
            if index_snp in element:
                selected_mhs.append(list(element))
        return selected_mhs

    def _GTbyHS(self, geno_df):
        """Convert genotype to haplotype using Rscript"""
        input_file = 'temp_haplotype_input.tsv'
        output_file = 'temp_haplotype_output.tsv'
        geno_df.to_csv(input_file, sep='\t', index=False)
        r_script_path = os.path.join(os.path.dirname(__file__), '..', 'MH_phasing.R')
        run_rscript_command(r_script_path, input_file, output_file)
        result_df = pd.read_csv(output_file, sep='\t')
        return result_df
  
    def _phase_mhs(self, mhs_list, input_prefix, sample_info):
        """
        Extract genotypes and phase each MH.
        Returns list of dicts: {'mh': [...], 'phased': DataFrame with hap alleles + IID + population}
        """
        sample_info = sample_info.copy()
        sample_info.columns = ['IID', 'population']
        snps = set()
        for mh in mhs_list:
            snps.update(mh)
        cmd = f'plink --bfile {input_prefix} --snps {", ".join(snps)} --recode --out tem_file_for_calculate_Ae'
        run_plink_command(cmd)
        dfPed = pd.read_csv('tem_file_for_calculate_Ae.ped', sep=' ', header=None)
        dfMap = pd.read_csv('tem_file_for_calculate_Ae.map', header=None, sep='\t')
        dfMap['a1'] = dfMap[1] + '.a1'
        dfMap['a2'] = dfMap[1] + '.a2'
        dfPed.columns = ['FID', 'IID', 'mother', 'father', 'sex', 'pheno'] + list(dfMap[['a1', 'a2']].to_numpy().flatten(order='C'))
        records = []
        for mh in mhs_list:
            label = [f'{snp}.a{allele}' for snp in mh for allele in [1, 2]]
            dfGeno = dfPed[label]
            dfPhased = self._GTbyHS(dfGeno)
            dfPhased = dfPhased.reset_index(drop=True)
            dfPhased = pd.concat([dfPhased, dfPed[['IID']]], axis=1)
            dfPhased = dfPhased.merge(sample_info, on='IID', how='inner')
            records.append({'mh': mh, 'phased': dfPhased})
        return records

    def _compute_Ae(self, records):
        """
        Compute per-population Ae and mean Ae from phased MH records.
        Adds to each record: ae_by_pop, mean_Ae, ae_text
        """
        for record in records:
            dfPhased = record['phased']
            ae_by_pop = {}
            ae_texts = []
            for population, dfPhased_sub in dfPhased.groupby('population'):
                genotypes = dfPhased_sub.iloc[:, :2].values.flatten()
                genotypes_counts = pd.Series(genotypes).value_counts()
                total_counts = len(genotypes)
                genotype_frequencies = genotypes_counts / total_counts
                sum_squared_frequencies = (genotype_frequencies ** 2).sum()
                ae_value = 1 / sum_squared_frequencies
                ae_by_pop[population] = ae_value
                ae_texts.append(f'Ae({population})={ae_value}')
            record['ae_by_pop'] = ae_by_pop
            record['mean_Ae'] = float(np.mean(list(ae_by_pop.values()))) if len(ae_by_pop) > 0 else 0.0
            record['ae_text'] = ', '.join(ae_texts)
        return records

    def _compute_In(self, records):
        """
        Compute Rosenberg's informativeness (In) from phased MH records
        (Rosenberg et al. 2003 Eq. 4; natural log; equal prior 1/K).
        Adds to each record: In
        """
        for record in records:
            dfPhased = record['phased']
            allele_series = pd.Series(dfPhased.iloc[:, :2].to_numpy().ravel())
            pop_series = pd.Series(np.repeat(dfPhased['population'].to_numpy(), 2))
            valid = allele_series.notna() & pop_series.notna()
            counts = pd.crosstab(pop_series[valid], allele_series[valid]).to_numpy(dtype=float)
            row_sums = counts.sum(axis=1, keepdims=True)
            valid_pops = row_sums[:, 0] > 0
            counts = counts[valid_pops]
            row_sums = row_sums[valid_pops]
            K = counts.shape[0]
            if K < 2:
                record['In'] = 0.0
                continue
            freqs = counts / row_sums
            p_bar = freqs.mean(axis=0)
            term1 = -np.sum(np.where(p_bar > 0, p_bar * np.log(np.where(p_bar > 0, p_bar, 1.0)), 0.0))
            term2 = np.sum(np.where(freqs > 0, (freqs / K) * np.log(np.where(freqs > 0, freqs, 1.0)), 0.0))
            record['In'] = float(term1 + term2)
        return records

    def screen_mhs_by_scgwas(self, input_prefix, sample_info, mhs_file, p_threshold, 
                           output, Ae_threshold=None, loop_times=None,
                           disable_dedup_by_In=False):
        """
        Screen microhaplotypes based on stepwise conditional GWAS
        
        Parameters:
            input_prefix (str): PLINK binary file prefix
            sample_info (str): Sample information file
            mhs_file (str): Microhaplotype file from previous step
            p_threshold (float): GWAS p-value threshold
            Ae_threshold (float, optional): Effective number of alleles threshold
            output (str): Output file name
            loop_times (int, optional): Maximum GWAS loop times, default unlimited
            disable_dedup_by_In (bool): If False (default), keep only the max-In MH
                per index SNP and name it {pop}_{round}. If True, keep all passing
                MHs and name them {pop}_{round}_{k}.
            
        Returns:
            str: Screened microhaplotype file path
        """
        # Parameter validation
        if not os.path.exists(f"{input_prefix}.bed"):
            raise FileNotFoundError(f"PLINK file not found: {input_prefix}.bed")
        if not os.path.exists(mhs_file):
            raise FileNotFoundError(f"Microhaplotype file not found: {mhs_file}")
        if p_threshold <= 0 or p_threshold > 1:
            raise ValueError("p_threshold must be between 0 and 1")
        if Ae_threshold is not None and Ae_threshold < 1:
            raise ValueError("Ae_threshold must be greater than or equal to 1")
        if loop_times is not None and loop_times <= 0:
            raise ValueError("loop_times must be greater than 0")
        if loop_times is None:
            loop_times = float('inf')
        
        print(f"Starting stepwise conditional GWAS-based microhaplotype screening, p threshold: {p_threshold}, Ae threshold: {Ae_threshold}, disable_dedup_by_In: {disable_dedup_by_In}")
        
        # Read all MHs and generate SNP list
        mhs_snp_set = set()
        mhs_list = []
        mhs_infile = open(mhs_file, 'r')
        mhs_infile.readline()
        for line in mhs_infile:
            line = line.strip().split('|')
            snp_list = line[1].split('-')
            mhs_snp_set.update(snp_list)
            mhs_list.append(tuple(snp_list))
        mhs_infile.close()
        mhs_list = tuple(mhs_list)
        
        mhs_snp_outfile = open('tmp.snplist', 'w')
        for snp in mhs_snp_set:
            mhs_snp_outfile.write(snp + '\n')
        mhs_snp_outfile.close()
        
        # Execute recoding
        sample_info_df = read_table(sample_info)
        sample_genotype_col = sample_info_df.columns[2]
        sample_genotype_all = sorted(sample_info_df[sample_genotype_col].unique().tolist())
        
        sample_recoded_df = pd.DataFrame()
        sample_recoded_df['FID'] = sample_info_df[sample_info_df.columns[0]]
        sample_recoded_df['IID'] = sample_info_df[sample_info_df.columns[1]]
        
        for genotype in sample_genotype_all:
            sample_recoded_df[genotype] = (sample_info_df[sample_genotype_col] == genotype).astype(int) + 1
        
        sample_recoded_df.to_csv('tmp.sample', sep='\t', index=False)
        
        # Multiple SCGWAS loops
        output_file = open(output, 'w')
        
        for genotype in sample_genotype_all:
            print(f"Processing genotype: {genotype}")
            
            # First GWAS
            cmd = f'plink --bfile {input_prefix} --extract tmp.snplist --pheno tmp.sample --pheno-name {genotype} --logistic hide-covar --ci 0.95 --allow-no-sex --out SCGWAS_{genotype}_1'
            run_plink_command(cmd)
            
            index_snps = []
            exclud_snps = set()
            i = 1
            loop_clock = loop_times
            
            while loop_clock > 0:
                # Process PLINK result file line by line with Python, filter lines with p-value less than threshold
                infile = open(f'SCGWAS_{genotype}_{i}.assoc.logistic', 'r')
                infile.readline()
                outfile = open(f'SCGWAS_{genotype}_{i}.filter.assoc.logistic', 'w')
                for line in infile:
                    line = line.strip().split()
                    if line[11] != 'NA' and float(line[11]) < p_threshold:
                        outfile.write(f'{line[1]} {line[0]} {line[2]} {line[11]}\n')
                infile.close()
                outfile.close()
                data_gwas = pd.read_csv(f'SCGWAS_{genotype}_{i}.filter.assoc.logistic', sep=' ', header=None, names=['SNP', 'CHR', 'BP', 'P'], dtype={'SNP': str, 'CHR': str, 'BP': str, 'P': float})
                if data_gwas.shape[0] == 0:
                    print(f'{genotype} Loop {i}: SCGWAS_{genotype}_{i}.filter.assoc.logistic is empty, the process for {genotype} is finished')
                    break
                
                # Tie-break index SNPs: smaller P, then smaller CHR, then smaller BP (stable)
                data_gwas['CHR_num'] = pd.to_numeric(data_gwas['CHR'], errors='coerce')
                data_gwas['BP_num'] = pd.to_numeric(data_gwas['BP'], errors='coerce')
                data_gwas = data_gwas.sort_values(
                    by=['P', 'CHR_num', 'BP_num'], kind='mergesort', na_position='last'
                )
                
                for j in range(data_gwas.shape[0]):
                    index_snp = data_gwas.iloc[j, 0]
                    index_snp_chr = data_gwas.iloc[j, 1]
                    print(f'{genotype} Loop {i}: {index_snp} is selected')
                    
                    selected_mhs = self._find_mhs(index_snp, mhs_list)
                    print(f'{genotype} Loop {i}: {index_snp} in MHs: {selected_mhs}')
                    
                    # Always phase, compute Ae and In; filter by Ae threshold only when provided
                    mh_records = self._phase_mhs(selected_mhs, input_prefix, sample_info_df.iloc[:, 1:3])
                    mh_records = self._compute_Ae(mh_records)
                    mh_records = self._compute_In(mh_records)
                    if Ae_threshold is not None:
                        kept_records = [r for r in mh_records if r['mean_Ae'] >= Ae_threshold]
                    else:
                        kept_records = mh_records

                    # Default: highest In; ties -> fewer SNPs, then lexicographically smaller first SNP ID
                    if (not disable_dedup_by_In) and len(kept_records) > 0:
                        best_record = min(
                            kept_records,
                            key=lambda r: (-r['In'], len(r['mh']), r['mh'][0])
                        )
                        kept_records = [best_record]
                    
                    if len(kept_records) == 0:
                        print(f'{genotype} Loop {i}: no MHs of {index_snp} passing Ae check, {index_snp} is excluded')
                        exclud_snps.add(index_snp)
                        continue
                    else:
                        kept_mhs = [r['mh'] for r in kept_records]
                        print(f'{genotype} Loop {i}: {kept_mhs} of {index_snp} passing Ae check, add {index_snp} to corvariant and process next loop')
                        index_snps.append(index_snp)
                        
                        for k in range(len(kept_records)):
                            if disable_dedup_by_In:
                                dict_key = f'{genotype}_{i}_{k + 1}'
                            else:
                                dict_key = f'{genotype}_{i}'
                            record = kept_records[k]
                            output_file.write('>' + dict_key + '\n*' + index_snp + '\t' + index_snp_chr + '\t' + record['ae_text'] + '\tIn=' + str(record['In']) + '\n' + '\t'.join(record['mh']) + '\n')
                            exclud_snps.update(record['mh'])
                        
                        del data_gwas
                        collect()
                        break
                else:
                    print(f'{genotype} Loop {i}: No SNPs having MHs passing Ae check, the process for {genotype} is finished')
                    break
                
                # Write indexSNPs to covariate file, write SNPs to be excluded to snplist
                snp_file = open(f'SCGWAS_{genotype}_{i}_indexSNPs.snplist', 'w')
                for snp in index_snps:
                    snp_file.write(snp + '\n')
                snp_file.close()
                
                exclud_snp_file = open(f'SCGWAS_{genotype}_{i}_excludSNPs.snplist', 'w')
                for snp in exclud_snps:
                    exclud_snp_file.write(snp + '\n')
                exclud_snp_file.close()
                
                cmd = f'plink --bfile {input_prefix} --extract SCGWAS_{genotype}_{i}_indexSNPs.snplist --recodeA --out SCGWAS_{genotype}_{i}_cov'
                run_plink_command(cmd)
                
                covar_file = open(f'SCGWAS_{genotype}_{i}_cov.raw', 'r')
                first_line = covar_file.readline().strip().split()
                covar_name = ' '.join(first_line[6:])
                covar_file.close()
                
                cmd = f'plink --bfile {input_prefix} --extract tmp.snplist --pheno tmp.sample --pheno-name {genotype} --exclude SCGWAS_{genotype}_{i}_excludSNPs.snplist --logistic hide-covar --ci 0.95 --allow-no-sex --covar SCGWAS_{genotype}_{i}_cov.raw --covar-name {covar_name} --out SCGWAS_{genotype}_{i+1}'
                run_plink_command(cmd)
                
                loop_clock -= 1
                i += 1
        
        output_file.close()
        
        print(f"Stepwise conditional GWAS screening completed, output file: {output}")
        return output 