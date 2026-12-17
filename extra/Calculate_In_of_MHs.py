import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description = 'Calculate Rosenberg In of MHs')
parser.add_argument('--mhs-genotype-file', '-g', type=str, required=True,
                       help='MHs genotype file')
parser.add_argument('--sample-info-file', '-s', type=str, required=True,
                       help='Sample information file')
parser.add_argument('--output-prefix', '-o', type=str, required=True,
                       help='Output filename prefix')
args = parser.parse_args()
mhs_genotype_file = args.mhs_genotype_file
sample_info_file = args.sample_info_file
output_prefix = args.output_prefix

# Reshape MH-genotype dataframe
MHs_genotype_df = pd.read_csv(mhs_genotype_file, sep='\t').iloc[:, 1:]
MHs_genotype_long = pd.melt(MHs_genotype_df, id_vars = 'IID', var_name = 'Locus.Allele', value_name = 'Genotype')
MHs_genotype_long[['Locus', 'Allele']] = MHs_genotype_long['Locus.Allele'].str.rsplit('.', n = 1, expand = True)
del(MHs_genotype_long['Locus.Allele'])
MHs_genotype_wide = MHs_genotype_long.pivot(index = ['IID', 'Allele'], columns = 'Locus', values = 'Genotype').reset_index().drop(columns = ['Allele'])

# Add sample information
sample_info_df = pd.read_csv(sample_info_file, sep='\t').iloc[:, 1:]
sample_info_df.columns = ['IID', 'population']
MHs_genotype_wide_withInfo = pd.merge(MHs_genotype_wide, sample_info_df, on = 'IID', how = 'left')

# Calculate Rosenberg In (Eq. 4; natural log; equal prior 1/K)
loci = [c for c in MHs_genotype_wide.columns if c != 'IID']
In_values = []
for locus in loci:
    allele_series = MHs_genotype_wide_withInfo[locus]
    pop_series = MHs_genotype_wide_withInfo['population']
    valid = allele_series.notna() & pop_series.notna()
    counts = pd.crosstab(pop_series[valid], allele_series[valid]).to_numpy(dtype = float)
    row_sums = counts.sum(axis = 1, keepdims = True)
    valid_pops = row_sums[:, 0] > 0
    counts = counts[valid_pops]
    row_sums = row_sums[valid_pops]
    K = counts.shape[0]
    if K < 2:
        In_values.append(0.0)
        continue
    freqs = counts / row_sums
    p_bar = freqs.mean(axis = 0)
    term1 = -np.sum(np.where(p_bar > 0, p_bar * np.log(np.where(p_bar > 0, p_bar, 1.0)), 0.0))
    term2 = np.sum(np.where(freqs > 0, (freqs / K) * np.log(np.where(freqs > 0, freqs, 1.0)), 0.0))
    In_values.append(float(term1 + term2))

InTable = pd.DataFrame({'I_n': In_values}, index = loci)
InTable.index.name = None
InTable.to_excel(output_prefix + '_InTable.xlsx', index = True, header = True)
