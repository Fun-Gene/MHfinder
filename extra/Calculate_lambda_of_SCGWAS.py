import argparse
import os
from scipy.stats import chi2

parser = argparse.ArgumentParser(description='Calculate genomic-control lambda for each SCGWAS round')
parser.add_argument('--mhs-info-file', '-m', type=str, required=True,
                    help='MHs information file')
parser.add_argument('--scgwas-dir', '-d', type=str, required=True,
                    help='Directory of SCGWAS results')
parser.add_argument('--output', '-o', type=str, required=True,
                    help='Output TSV path')
args = parser.parse_args()
mhs_info_file = args.mhs_info_file
scgwas_dir = args.scgwas_dir.rstrip('/\\')
output = args.output
if not output.lower().endswith('.tsv'):
    output = output + '.tsv'

# Median of chi-square with 1 df. lambda = median(STAT^2) / this value.
null_chi2_median = float(chi2.ppf(0.5, 1))


def lambda_gc_of_assoc(assoc_path):
    """lambda from one assoc.logistic file, using every ADD row as written."""
    chi2_values = []
    assoc_file = open(assoc_path, 'r')
    assoc_file.readline()
    for gwas_line in assoc_file:
        cols = gwas_line.split()
        if len(cols) < 12 or cols[4] != 'ADD':
            continue
        if cols[10] == 'NA' or cols[11] == 'NA':
            continue
        stat = float(cols[10])
        if stat != stat:
            continue
        chi2_values.append(stat * stat)
    assoc_file.close()
    chi2_values.sort()
    n_values = len(chi2_values)
    if n_values == 0:
        raise RuntimeError('No ADD statistics in ' + assoc_path)
    mid = n_values // 2
    if n_values % 2 == 1:
        median_chi2 = chi2_values[mid]
    else:
        median_chi2 = (chi2_values[mid - 1] + chi2_values[mid]) / 2
    return median_chi2 / null_chi2_median


pops = []
max_round = {}
infile = open(mhs_info_file, 'r')
i = 1
for line in infile:
    if i % 3 == 1:
        parts = line.strip().lstrip('>').split('_')
        pop = parts[0]
        rnd = int(parts[1])
        if pop not in max_round:
            pops.append(pop)
            max_round[pop] = rnd
        elif rnd > max_round[pop]:
            max_round[pop] = rnd
    i += 1
infile.close()

outfile = open(output, 'w')
outfile.write('population\tround\tlambda\n')
for pop in pops:
    last_round = max_round[pop] + 1
    for rnd in range(1, last_round + 1):
        assoc_path = os.path.join(scgwas_dir, 'SCGWAS_' + pop + '_' + str(rnd) + '.assoc.logistic')
        if not os.path.exists(assoc_path):
            raise FileNotFoundError('Final-round or earlier assoc file not found: ' + assoc_path)
        lam = lambda_gc_of_assoc(assoc_path)
        outfile.write(pop + '\t' + str(rnd) + '\t' + str(lam) + '\n')
        print(pop + '\t' + str(rnd) + '\t' + str(lam))
outfile.close()
print('Wrote ' + output)
