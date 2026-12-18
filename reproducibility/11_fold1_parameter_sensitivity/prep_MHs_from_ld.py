#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Build candidate microhaplotypes from an existing .ld file, without calling plink.
# The rules match MHfinder prep-MHs; only the LD calculation is skipped.
# r2 = 1 means no r2 limit (the value must be within 0 to 1, and r2 never exceeds 1).

import sys
import argparse


def is_not_subset_any(checked_set, sets_list):
    # Skip this SNP set when an existing candidate already contains it.
    for element in sets_list:
        if checked_set.issubset(element):
            return False
    return True


def find_cliques(unmatch):
    # Same Bron-Kerbosch as the original program: maximal cliques of SNPs that all pass the r2 rule.
    cliques = []

    def bron_kerbosch(R=set(), P=set(), X=set()):
        if not P and not X:
            if len(R) > 1:
                cliques.append(R)
            return
        candidates = P.union(X)
        u = max(candidates, key=lambda x: (len(P.intersection(unmatch[x])), -x))
        for v in sorted(P.difference(unmatch[u])):
            newR = R.copy()
            newR.add(v)
            newP = P.intersection(unmatch[v])
            newX = X.intersection(unmatch[v])
            bron_kerbosch(newR, newP, newX)
            P.remove(v)
            X.add(v)
        return

    bron_kerbosch(P=set(range(len(unmatch))))
    return cliques


parser = argparse.ArgumentParser(description='Build candidate microhaplotypes from an existing ld file')
parser.add_argument('--ld-file', required=True, help='Existing plink .ld file')
parser.add_argument('--length-threshold', type=int, required=True, help='Maximum distance between the two end SNPs, in bp')
parser.add_argument('--min-site-number', type=int, required=True, help='Minimum number of SNPs in one microhaplotype')
parser.add_argument('--r2-threshold', type=float, required=True, help='r2 between any two SNPs must be at most this value; 1 means no limit')
parser.add_argument('--output', required=True, help='Candidate microhaplotype output file')
args = parser.parse_args()

ld_file = args.ld_file
length_threshold = args.length_threshold
min_site_number = args.min_site_number
r2_threshold = args.r2_threshold
output = args.output

if length_threshold <= 0:
    print('length threshold must be greater than 0', file=sys.stderr)
    sys.exit(1)
if min_site_number < 2:
    print('minimum site number must be at least 2', file=sys.stderr)
    sys.exit(1)
if r2_threshold < 0 or r2_threshold > 1:
    print('r2 threshold must be between 0 and 1; use 1 for no limit', file=sys.stderr)
    sys.exit(1)

print('Building candidates, length %s bp, minimum %s sites, r2 %s' % (length_threshold, min_site_number, r2_threshold))
print('Reading ld file: %s' % ld_file)


def handle_site_group(site_group, state, screen_rem_chr, mhs_pri_rem, outfile):
    # Handle pairs collected for one anchor SNP. Same logic as the two blocks in prep-MHs.
    if len(site_group) < min_site_number - 1:
        return mhs_pri_rem
    mh_pri = set([site_group[0][2]] + [site_group[i][5] for i in range(len(site_group))])
    if not is_not_subset_any(mh_pri, mhs_pri_rem):
        return mhs_pri_rem
    mhs_pri_rem.append(mh_pri)
    if len(mhs_pri_rem) > length_threshold:
        mhs_pri_rem = mhs_pri_rem[1:]

    front_site_info = [site_group[0][i] for i in [2, 0, 1]]
    headless_mh_waiting_check = [site_group[i][5] for i in range(len(site_group))]
    ld_line = state['ld_line']

    while ld_line and len(ld_line) > 0 and ld_line[0] != front_site_info[1] and ld_line[0] in screen_rem_chr:
        next_line = infile2.readline()
        if not next_line:
            break
        ld_line = next_line.strip().split()

    while ld_line and len(ld_line) > 0 and ld_line[0] == front_site_info[1] and int(ld_line[1]) < int(front_site_info[2]) + length_threshold:
        state['ld_rem_pos'].append(int(ld_line[1]))
        state['ld_rem_pair'].append('%s-%s' % (ld_line[2], ld_line[5]))
        state['ld_rem_r2'].append(float(ld_line[6]))
        next_line = infile2.readline()
        if not next_line:
            break
        ld_line = next_line.strip().split()

    pair_index = 0
    while pair_index < len(state['ld_rem_pos']) and state['ld_rem_pos'][pair_index] < int(front_site_info[2]):
        pair_index += 1

    state['ld_rem_pos'] = state['ld_rem_pos'][pair_index:]
    state['ld_rem_pair'] = state['ld_rem_pair'][pair_index:]
    state['ld_rem_r2'] = state['ld_rem_r2'][pair_index:]
    state['ld_line'] = ld_line

    unmatch = [set() for i in headless_mh_waiting_check]
    for m in range(len(headless_mh_waiting_check) - 1):
        for n in range(m + 1, len(headless_mh_waiting_check)):
            pair = '%s-%s' % (headless_mh_waiting_check[m], headless_mh_waiting_check[n])
            if pair in state['ld_rem_pair']:
                r2 = state['ld_rem_r2'][state['ld_rem_pair'].index(pair)]
                if r2 <= r2_threshold:
                    unmatch[m].add(n)
                    unmatch[n].add(m)
            else:
                raise ValueError('pair not found')

    cliques = find_cliques(unmatch)
    for clique in cliques:
        if len(clique) >= min_site_number - 1:
            clique = list(clique)
            clique.sort()
            headless_mh_formal = [headless_mh_waiting_check[i] for i in clique]
            outfile.write('%s|%s-%s\n' % (front_site_info[1], front_site_info[0], '-'.join(headless_mh_formal)))
    return mhs_pri_rem


outfile = open(output, 'w')
outfile.write('chr|SNP1-SNP2...SNPn\n')
infile1 = open(ld_file, 'r')
infile2 = open(ld_file, 'r')
infile1.readline()
infile2.readline()

screen_rem_chr = []
anchor_line = infile1.readline().strip().split()
screen_rem_chr.append(anchor_line[0])
site_group = []
if float(anchor_line[6]) <= r2_threshold and int(anchor_line[1]) + length_threshold > int(anchor_line[4]):
    site_group.append(anchor_line)

state = {
    'ld_rem_pos': [],
    'ld_rem_pair': [],
    'ld_rem_r2': [],
    'ld_line': infile2.readline().strip().split(),
}
mhs_pri_rem = []

for line in infile1:
    line = line.strip().split()
    if line[2] == anchor_line[2]:
        if float(line[6]) <= r2_threshold and int(line[1]) + length_threshold > int(line[4]):
            site_group.append(line)
    else:
        if line[0] not in screen_rem_chr:
            screen_rem_chr.append(line[0])
            state['ld_rem_pos'] = []
            state['ld_rem_pair'] = []
            state['ld_rem_r2'] = []
        mhs_pri_rem = handle_site_group(site_group, state, screen_rem_chr, mhs_pri_rem, outfile)
        site_group = []
        anchor_line = line[:]
        if float(anchor_line[6]) <= r2_threshold:
            site_group.append(anchor_line)
else:
    mhs_pri_rem = handle_site_group(site_group, state, screen_rem_chr, mhs_pri_rem, outfile)

infile1.close()
infile2.close()
outfile.close()

print('Finished: %s' % output)
