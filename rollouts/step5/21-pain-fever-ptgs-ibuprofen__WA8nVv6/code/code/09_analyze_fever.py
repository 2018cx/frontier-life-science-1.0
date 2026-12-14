import pathlib
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

SOURCE = pathlib.Path('/app/analysis/data/pone.0166153.s001.pzfx')
OUT = pathlib.Path('/app/analysis/outputs')
NS = {'g': 'http://graphpad.com/prism/Prism.htm'}
root = ET.parse(SOURCE).getroot()
table = root.find("g:Table[@ID='Table0']", NS)
columns = []
for column in table.findall('g:YColumn', NS):
    values = [np.nan if node.text is None else float(node.text.replace(',', '.')) for node in column.iter('{http://graphpad.com/prism/Prism.htm}d')]
    columns.append(np.array(values, dtype=float).reshape(10, 241).T)
padded = np.stack(columns, axis=1)
labels = ['WT_NaCl', 'WT_LPS', 'COX1_to_COX2_NaCl', 'COX1_to_COX2_LPS']
group_sizes = [int(np.isfinite(padded[:, group, :]).any(axis=0).sum()) for group in range(4)]
groups = [padded[:, group, :group_sizes[group]] for group in range(4)]
raw_groups = [group.copy() for group in groups]
groups = [pd.DataFrame(group).interpolate(limit_direction='both').to_numpy() for group in groups]
assert group_sizes == [10, 10, 4, 4], group_sizes
assert all(np.isfinite(group[:14]).all() and np.isfinite(group[17:]).all() for group in groups)
interpolated_points = [(group_index, int(row), int(animal) + 1) for group_index, raw in enumerate(raw_groups) for row, animal in np.argwhere(~np.isfinite(raw)) if row not in (14, 15, 16)]
print('INTERPOLATED NON-TRANSITION POINTS', interpolated_points)
long = []
for group_index, label in enumerate(labels):
    group = groups[group_index]
    for animal in range(group.shape[1]):
        for row in range(241):
            long.append({'group': label, 'animal': animal + 1, 'observation': row, 'temperature_C': raw_groups[group_index][row, animal]})
pd.DataFrame(long).to_csv(OUT / 'fever_temperature_long.csv', index=False)
rows = []
animal_rows = []
for group_index, label in enumerate(labels):
    group = groups[group_index]
    baseline = group[:14].mean(axis=0)
    post = group[17:]
    delta = post - baseline[None, :]
    peak_index = int(np.argmax(delta.mean(axis=1)))
    for animal in range(group.shape[1]):
        animal_rows.append({
            'group': label,
            'animal': animal + 1,
            'baseline_C': baseline[animal],
            'post_mean_delta_C': delta[:, animal].mean(),
            'post_auc_delta_C_observation': np.trapezoid(delta[:, animal], dx=1),
            'post_peak_delta_C': delta[:, animal].max(),
            'early_post_mean_delta_C': delta[:14, animal].mean(),
            'late_post_mean_delta_C': delta[14:, animal].mean(),
        })
    rows.append({
        'group': label,
        'n': group.shape[1],
        'baseline_mean_C': baseline.mean(),
        'baseline_sd_C': baseline.std(ddof=1),
        'post_mean_delta_C': delta.mean(),
        'post_mean_delta_sd_C': delta.mean(axis=0).std(ddof=1),
        'post_auc_delta_C_observation': np.trapezoid(delta.mean(axis=1), dx=1),
        'peak_mean_delta_C': delta.mean(axis=1).max(),
        'peak_observation_index': peak_index,
        'early_post_mean_delta_C': delta[:14].mean(),
        'late_post_mean_delta_C': delta[14:].mean(),
    })
animals = pd.DataFrame(animal_rows)
animals.to_csv(OUT / 'fever_animal_summaries.csv', index=False)
pd.DataFrame(rows).to_csv(OUT / 'fever_group_summaries.csv', index=False)
tests = []
def compare(name, left, right):
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    mw = stats.mannwhitneyu(left, right, alternative='two-sided', method='exact')
    welch = stats.ttest_ind(left, right, equal_var=False)
    tests.append({'comparison': name, 'n_left': len(left), 'n_right': len(right), 'left_mean': left.mean(), 'right_mean': right.mean(), 'difference_left_minus_right': left.mean() - right.mean(), 'welch_t': welch.statistic, 'welch_df': welch.df, 'welch_p': welch.pvalue, 'mann_whitney_U': mw.statistic, 'mann_whitney_p': mw.pvalue})
compare('WT_LPS minus WT_NaCl post-baseline change', animals.query("group == 'WT_LPS'").post_mean_delta_C, animals.query("group == 'WT_NaCl'").post_mean_delta_C)
compare('Mutant_LPS minus mutant_NaCl post-baseline change', animals.query("group == 'COX1_to_COX2_LPS'").post_mean_delta_C, animals.query("group == 'COX1_to_COX2_NaCl'").post_mean_delta_C)
wt_lps = animals.query("group == 'WT_LPS'").post_mean_delta_C.to_numpy()
wt_nacl = animals.query("group == 'WT_NaCl'").post_mean_delta_C.to_numpy()
mut_lps = animals.query("group == 'COX1_to_COX2_LPS'").post_mean_delta_C.to_numpy()
mut_nacl = animals.query("group == 'COX1_to_COX2_NaCl'").post_mean_delta_C.to_numpy()
wt_centered = wt_lps - wt_nacl.mean()
mut_centered = mut_lps - mut_nacl.mean()
compare('Difference-in-differences: WT LPS effect minus mutant LPS effect', wt_centered, mut_centered)
rng = np.random.default_rng(20261210)
did_observed = (wt_lps.mean() - wt_nacl.mean()) - (mut_lps.mean() - mut_nacl.mean())
did_bootstrap = np.array([(rng.choice(wt_lps, len(wt_lps), replace=True).mean() - rng.choice(wt_nacl, len(wt_nacl), replace=True).mean()) - (rng.choice(mut_lps, len(mut_lps), replace=True).mean() - rng.choice(mut_nacl, len(mut_nacl), replace=True).mean()) for _ in range(100000)])
pd.DataFrame({'did_observed_C': [did_observed], 'bootstrap_ci95_low_C': [np.quantile(did_bootstrap, 0.025)], 'bootstrap_ci95_high_C': [np.quantile(did_bootstrap, 0.975)], 'bootstrap_replicates': [len(did_bootstrap)], 'seed': [20261210]}).to_csv(OUT / 'fever_did_bootstrap.csv', index=False)
print('DID', did_observed, 'bootstrap 95% CI', np.quantile(did_bootstrap, [0.025, 0.975]))
compare('Baseline WT_LPS minus WT_NaCl', animals.query("group == 'WT_LPS'").baseline_C, animals.query("group == 'WT_NaCl'").baseline_C)
compare('Baseline mutant_LPS minus mutant_NaCl', animals.query("group == 'COX1_to_COX2_LPS'").baseline_C, animals.query("group == 'COX1_to_COX2_NaCl'").baseline_C)
compare('Early handling response: WT_LPS minus mutant_LPS', animals.query("group == 'WT_LPS'").early_post_mean_delta_C, animals.query("group == 'COX1_to_COX2_LPS'").early_post_mean_delta_C)
tests_frame = pd.DataFrame(tests)
primary = tests_frame.iloc[:3].copy()
order = np.argsort(primary.mann_whitney_p.to_numpy())
adjusted = np.empty(len(primary))
running = 0.0
for rank, index in enumerate(order):
    running = max(running, min(1.0, (len(primary) - rank) * primary.iloc[index].mann_whitney_p))
    adjusted[index] = running
tests_frame.loc[primary.index, 'holm_p_primary_three'] = adjusted
tests_frame.to_csv(OUT / 'fever_statistical_tests.csv', index=False)
fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
for group_index, label in enumerate(labels):
    group = groups[group_index]
    mean = group.mean(axis=1)
    sem = group.std(axis=1, ddof=1) / np.sqrt(group.shape[1])
    axes[0].plot(np.arange(241), mean, label=f'{label} (n={group.shape[1]})', linewidth=1.8)
    axes[0].fill_between(np.arange(241), mean - sem, mean + sem, alpha=0.15)
    axes[1].plot(np.arange(241), mean - group[:14].mean(), label=label, linewidth=1.8)
for axis in axes:
    axis.axvspan(14, 16, color='gray', alpha=0.2)
    axis.axvline(15, color='black', linestyle='--', linewidth=1)
    axis.set_ylabel('Temperature (C)' if axis is axes[0] else 'Change from pre-injection baseline (C)')
axes[0].legend(ncol=2, fontsize=8)
axes[1].set_xlabel('Observation index (rows 14-16 excluded; no sampling interval deposited)')
fig.tight_layout()
fig.savefig('/app/analysis/figures/fever_trajectories.png', dpi=180)
print('GROUP SUMMARIES')
print(pd.DataFrame(rows).to_string(index=False))
print('\nSTATISTICAL TESTS')
print(tests_frame.to_string(index=False))
print('\nGROUP SIZES', group_sizes, 'shape', padded.shape, 'excluded transition rows 14-16')
