import os
import pandas as pd

script_dir = os.path.dirname(os.path.abspath(__file__))
drop_columns = ['In', 'Ae(AFR)', 'Ae(AMR)', 'Ae(EAS)', 'Ae(EUR)', 'Ae(SAS)']
keep_columns = ['fold', 'Name', 'Index SNP', 'Chr', 'MBP', 'Constitutional unit', 'N SNPs', 'Length (bp)']

fold_tables = []
for n in range(1, 6):
    path = os.path.join(script_dir, 'fold_%d' % n, 'fold_%d_organized_MHs_info.xlsx' % n)
    df = pd.read_excel(path)
    df = df.drop(columns=drop_columns)
    fold_tables.append(df)

# fold_1 stays in the original Excel row order and is the backbone.
# anchor is the fold_1 Name used to place this row.
rows = []
unit_owner = {}
fold1_names = {}
fold1_by_pop = {}

for _, rec in fold_tables[0].iterrows():
    orig_name = rec['Name']
    row = rec.to_dict()
    row['fold'] = 'fold_1'
    row['Name'] = 'fold_1_' + orig_name
    row['anchor'] = orig_name
    row['exact'] = True
    rows.append(row)
    unit_owner[rec['Constitutional unit']] = row
    fold1_names[orig_name] = row
    pop, round_text = orig_name.rsplit('_', 1)
    if pop not in fold1_by_pop:
        fold1_by_pop[pop] = []
    fold1_by_pop[pop].append((int(round_text), orig_name))

for n in range(2, 6):
    for _, rec in fold_tables[n - 1].iterrows():
        orig_name = rec['Name']
        unit = rec['Constitutional unit']
        prefixed = 'fold_%d_%s' % (n, orig_name)
        if unit in unit_owner:
            owner = unit_owner[unit]
            owner['Name'] = owner['Name'] + ', ' + prefixed
            continue

        pop, round_text = orig_name.rsplit('_', 1)
        rnd = int(round_text)
        if orig_name in fold1_names:
            anchor_name = orig_name
            exact = True
        else:
            # fold_1 has no row with this exact pop_round. Place it after the
            # nearest earlier round of the same population.
            candidates = fold1_by_pop[pop]
            lower = [item for item in candidates if item[0] <= rnd]
            if len(lower) > 0:
                anchor_name = max(lower)[1]
            else:
                anchor_name = min(candidates)[1]
            exact = False

        row = rec.to_dict()
        row['fold'] = 'fold_%d' % n
        row['Name'] = prefixed
        row['anchor'] = anchor_name
        row['exact'] = exact
        insert_at = 0
        for i, existing in enumerate(rows):
            if existing['anchor'] != anchor_name:
                continue
            # Same pop_round stays directly under the fold_1 row. A later round
            # that fold_1 does not have goes after that whole group.
            if exact and not existing['exact']:
                continue
            insert_at = i + 1
        rows.insert(insert_at, row)
        unit_owner[unit] = row

for row in rows:
    del row['anchor']
    del row['exact']

merged = pd.DataFrame(rows)
merged = merged[keep_columns]
out_path = os.path.join(script_dir, 'all_folds_organized_MHs_info_merge.xlsx')
merged.to_excel(out_path, index=False)
print('Wrote %s (%d rows)' % (out_path, len(merged)))
