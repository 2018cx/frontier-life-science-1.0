import pandas as pd
from pathlib import Path

root = Path('/app/analysis/trials_selected')
selected = {
    'NCT00174915': [284225432, 284225433, 284225435, 284225437, 284225439, 284225441],
    'NCT00102440': [283919326, 283919327, 283919329, 283919330, 283919335],
    'NCT00175019': [283894181, 283894182, 283894183, 283894184, 283894185, 283894189, 283894191, 283894192],
    'NCT01988402': [284356262, 284356265],
    'NCT01451645': [284476959, 284476960],
    'NCT02956278': [284379054, 284379055],
    'NCT03274063': [284149000, 284149001, 284149002, 284149003],
}
rows = []
for nct_id, outcome_ids in selected.items():
    directory = root / nct_id
    design = pd.read_csv(directory / 'designs.csv').iloc[0]
    outcomes = pd.read_csv(directory / 'outcomes.csv')
    groups = pd.read_csv(directory / 'result_groups.csv')
    measurements = pd.read_csv(directory / 'outcome_measurements.csv')
    counts = pd.read_csv(directory / 'outcome_counts.csv')
    for outcome_id in outcome_ids:
        outcome = outcomes.loc[outcomes['id'] == outcome_id].iloc[0]
        outcome_groups = groups.loc[groups['outcome_id'] == outcome_id]
        for _, group in outcome_groups.iterrows():
            group_measurements = measurements.loc[measurements['result_group_id'] == group['id']]
            group_counts = counts.loc[counts['result_group_id'] == group['id']]
            sample_size = group_counts.iloc[0]['count'] if len(group_counts) else None
            for _, measurement in group_measurements.iterrows():
                rows.append({
                    'nct_id': nct_id,
                    'allocation': design['allocation'],
                    'masking': design['masking'],
                    'outcome_id': outcome_id,
                    'outcome_title': outcome['title'],
                    'time_frame': outcome['time_frame'],
                    'group': group['title'],
                    'value': measurement['param_value'],
                    'units': measurement['units'],
                    'dispersion': measurement['dispersion_value'],
                    'dispersion_type': measurement['dispersion_type'],
                    'n': sample_size,
                })

output = pd.DataFrame(rows)
output.to_csv('/app/analysis/trial_evidence.tsv', sep='\t', index=False)
print('Trial evidence rows:', len(output))
for nct_id in selected:
    subset = output.loc[output['nct_id'] == nct_id]
    design = subset.iloc[0]
    print(f"\n{nct_id}: allocation={design['allocation']}, masking={design['masking']}")
    for _, row in subset.iterrows():
        print(f"{row['outcome_id']} | {row['outcome_title']} | {row['time_frame']} | {row['group']} | {row['value']} {row['units']} | spread={row['dispersion']} {row['dispersion_type']} | n={row['n']}")
