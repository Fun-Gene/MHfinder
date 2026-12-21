import argparse
from math import comb
from random import seed
from random import sample
from itertools import combinations
import os
import multiprocessing as mp
import numpy as np
import pandas as pd
from sklearn import preprocessing
from sklearn.naive_bayes import CategoricalNB
from scipy.special import logsumexp
from sklearn import metrics

parser = argparse.ArgumentParser(
    description='Leave-one-out Naive Bayes simulation of randomly kept MH subsets'
)
parser.add_argument('--mhs-genotype-file', '-g', type=str, required=True,
                    help='MHs genotype file')
parser.add_argument('--sample-info-file', '-s', type=str, required=True,
                    help='Sample information file')
parser.add_argument('--random-seed', '-r', type=int, default=1234,
                    help='Random seed (default: 1234)')
parser.add_argument('--times', '-t', type=int, default=10000,
                    help='Number of random subset simulations for each kept size (default: 10000)')
parser.add_argument('--threads', type=int, default=None,
                    help='Number of parallel processes (default: min(10, CPU count - 1), at least 1)')
parser.add_argument('--output-dir', '-d', type=str, required=True,
                    help='Output directory')
args = parser.parse_args()
if args.times < 1:
    parser.error('--times must be >= 1')
if args.threads is not None and args.threads < 1:
    parser.error('--threads must be >= 1')
mhs_genotype_file = args.mhs_genotype_file
sample_info_file = args.sample_info_file
random_seed = args.random_seed
sim_times = args.times
output_dir = args.output_dir.rstrip('/\\')
cpu_count = os.cpu_count() or 1
if args.threads is None:
    num_processes = max(1, min(10, cpu_count - 1))
else:
    num_processes = args.threads


def generate_random_combinations(total_elements, sample_size, num_combinations, random_seed=None):
    if random_seed is not None:
        seed(random_seed)
        np.random.seed(random_seed)

    num_all_combinations = comb(total_elements, sample_size)
    if num_combinations > num_all_combinations:
        random_combinations = list(combinations(list(range(total_elements)), sample_size))
        random_combinations = [set(element) for element in random_combinations]
    elif num_combinations > num_all_combinations * 0.05:
        all_combinations = list(combinations(list(range(total_elements)), sample_size))
        all_combinations = [set(element) for element in all_combinations]
        random_combinations = sample(all_combinations, num_combinations)
    else:
        random_combinations = []
        while len(random_combinations) < num_combinations:
            elements = list(range(total_elements))
            combination = set(sample(elements, sample_size))
            if combination not in random_combinations:
                random_combinations.append(combination)
    return random_combinations


def joint_log_likelihood(X, CNB):
    # Unknown haplotypes encoded as -1 are skipped (no likelihood contribution)
    jll = np.zeros(CNB.class_count_.shape[0])
    for j in range(CNB.n_features_in_):
        n_cat = CNB.feature_log_prob_[j].shape[1]
        indice1 = int(X[0, j])
        indice2 = int(X[1, j])
        if 0 <= indice1 < n_cat:
            jll += CNB.feature_log_prob_[j][:, indice1]
        if 0 <= indice2 < n_cat:
            jll += CNB.feature_log_prob_[j][:, indice2]
    total_ll = jll + CNB.class_log_prior_
    return total_ll


def encode_train_test(train_raw, test_raw):
    # Fit OrdinalEncoder on train only; unseen test alleles -> -1
    train_num = np.empty(train_raw.shape, dtype=int)
    test_num = np.empty(test_raw.shape, dtype=int)
    for j in range(train_raw.shape[1]):
        enc = preprocessing.OrdinalEncoder(handle_unknown='use_encoded_value', unknown_value=-1)
        train_num[:, j] = enc.fit_transform(train_raw[:, j].reshape(-1, 1)).ravel().astype(int)
        test_num[:, j] = enc.transform(test_raw[:, j].reshape(-1, 1)).ravel().astype(int)
    return train_num, test_num


def single_simulation(simulation_data):
    j = simulation_data['simulation_id']
    random_combination = simulation_data['random_combination']
    geno_raw = simulation_data['geno_raw']
    populationTrue = simulation_data['populationTrue']
    yTwice = simulation_data['yTwice']
    popEncoder = simulation_data['popEncoder']
    n_MHs = simulation_data['n_MHs']
    class_names = list(popEncoder.classes_)
    try:
        kept_idx = list(random_combination)
        geno_kept = geno_raw[:, kept_idx]
        MHs_kept_IF = np.isin(list(range(n_MHs)), kept_idx).astype(int)
        probTable = np.zeros(shape=(len(populationTrue), len(class_names)))

        for k in range(len(populationTrue)):
            train_raw = np.delete(geno_kept, [2 * k, 2 * k + 1], axis=0)
            test_raw = geno_kept[2 * k: 2 * k + 2, ]
            trainX, testX = encode_train_test(train_raw, test_raw)
            trainY = np.concatenate([yTwice[:2 * k], yTwice[2 * k + 2:]])
            trainY = np.array(trainY)
            CNB = CategoricalNB()
            CNB.fit(trainX, trainY)
            jll = joint_log_likelihood(testX, CNB)
            log_prob_all = logsumexp(jll)
            normalizedLogProb = jll - log_prob_all
            probTable[k, ] = np.exp(normalizedLogProb)

        yPred = CNB.classes_[np.argmax(probTable, axis=1)]
        populationPred = list(popEncoder.inverse_transform(yPred))
        accuracy = metrics.accuracy_score(populationTrue, populationPred)

        AUC = []
        y_true = np.asarray(populationTrue)
        for cname in class_names:
            t_bin = (y_true == cname).astype(int)
            if 0 < t_bin.sum() < len(t_bin):
                AUC.append(metrics.roc_auc_score(t_bin, probTable[:, class_names.index(cname)]))
            else:
                AUC.append(np.nan)
        AUC = np.array(AUC, dtype=float)
        AUC_mean = float(np.nanmean(AUC))
        AUC_all = np.insert(AUC, 0, AUC_mean)

        return {
            'simulation_id': j,
            'accuracy': accuracy,
            'AUC_all': AUC_all,
            'populationPred': populationPred,
            'MHs_kept_IF': MHs_kept_IF,
            'success': True
        }
    except Exception as e:
        print(f'Simulation {j} failed: {e}')
        return {
            'simulation_id': j,
            'accuracy': 0.0,
            'AUC_all': np.zeros(len(class_names) + 1),
            'populationPred': [None] * len(populationTrue),
            'MHs_kept_IF': np.zeros(n_MHs),
            'success': False,
            'error': str(e)
        }


def run_simulations(simulation_data_list, n_proc):
    if n_proc == 1:
        results = [single_simulation(item) for item in simulation_data_list]
    else:
        with mp.Pool(processes=n_proc) as pool:
            results = pool.map(single_simulation, simulation_data_list)
    results.sort(key=lambda x: x['simulation_id'])
    return results


if __name__ == '__main__':
    mp.freeze_support()

    # Reshape MH-genotype dataframe
    MHs_genotype_df = pd.read_csv(mhs_genotype_file, sep='\t').iloc[:, 1:]
    MHs_genotype_long = pd.melt(MHs_genotype_df, id_vars='IID', var_name='Locus.Allele', value_name='Genotype')
    MHs_genotype_long[['Locus', 'Allele']] = MHs_genotype_long['Locus.Allele'].str.split('.', expand=True)
    del(MHs_genotype_long['Locus.Allele'])
    MHs_genotype_wide = MHs_genotype_long.pivot(
        index=['IID', 'Allele'], columns='Locus', values='Genotype'
    ).reset_index().drop(columns=['Allele'])

    # Add sample information
    sample_info_df = pd.read_csv(sample_info_file, sep='\t').iloc[:, 1:]
    sample_info_df.columns = ['IID', 'population']
    MHs_genotype_wide_withInfo = pd.merge(MHs_genotype_wide, sample_info_df, on='IID', how='left')

    mh_cols = [c for c in MHs_genotype_wide.columns if c != 'IID']
    geno_raw = MHs_genotype_wide_withInfo[mh_cols].to_numpy(dtype=object)

    populationTrue = list(MHs_genotype_wide_withInfo['population'])[::2]
    popEncoder = preprocessing.LabelEncoder()
    popEncoder.fit(MHs_genotype_wide_withInfo['population'].drop_duplicates())
    yTwice = popEncoder.transform(MHs_genotype_wide_withInfo['population'])
    IID = list(MHs_genotype_wide_withInfo['IID'])[::2]

    n_MHs = len(mh_cols)
    if n_MHs < 2:
        raise ValueError('Need at least 2 MHs to simulate random kept subsets')

    print(f'Use {num_processes} processes for parallel computation')
    print(f'Start simulating degradation, total features: {n_MHs}')

    os.makedirs(output_dir, exist_ok=True)

    for i in range(n_MHs - 1, 0, -1):
        print(f'\n=== Processing {i} features ===')
        print('Generate random combinations...')
        random_combination = generate_random_combinations(n_MHs, i, sim_times, random_seed=random_seed)

        kept_dir = os.path.join(output_dir, f'kept_{i}')
        os.makedirs(kept_dir, exist_ok=True)

        print('Prepare simulation data...')
        simulation_data_list = []
        for j in range(len(random_combination)):
            simulation_data_list.append({
                'simulation_id': j,
                'random_combination': random_combination[j],
                'geno_raw': geno_raw,
                'populationTrue': populationTrue,
                'yTwice': yTwice,
                'popEncoder': popEncoder,
                'n_MHs': n_MHs
            })

        print(f'Start {len(random_combination)} simulations...')
        results = run_simulations(simulation_data_list, num_processes)

        print('Collect and save results...')
        ACC_file = open(os.path.join(kept_dir, 'ACC.txt'), 'w')
        AUC_file = open(os.path.join(kept_dir, 'AUC.txt'), 'w')
        populationPredAll = []
        MHs_kept_IF_all = []
        successful_simulations = 0
        for result in results:
            if result['success']:
                ACC_file.write(str(result['accuracy']) + '\n')
                AUC_all_str = '\t'.join(map(str, list(result['AUC_all'])))
                AUC_file.write(AUC_all_str + '\n')
                populationPredAll.append(result['populationPred'])
                MHs_kept_IF_all.append(result['MHs_kept_IF'])
                successful_simulations += 1
            else:
                print(f"Simulation {result['simulation_id']} failed: {result.get('error', 'Unknown error')}")
        ACC_file.close()
        AUC_file.close()

        print(f'{successful_simulations} times simulations are successful')

        if populationPredAll:
            populationPredAll_df = pd.DataFrame(populationPredAll, columns=IID)
            populationPredAll_df.to_csv(
                os.path.join(kept_dir, 'populationPredAll.txt'), sep='\t', index=False
            )
            MHs_kept_IF_all_df = pd.DataFrame(MHs_kept_IF_all, columns=mh_cols)
            MHs_kept_IF_all_df.to_csv(
                os.path.join(kept_dir, 'MHs_kept_IF_all.txt'), sep='\t', index=False
            )
            print(f'Results saved to {kept_dir}')
        else:
            print('Warning: no successful simulation results')
