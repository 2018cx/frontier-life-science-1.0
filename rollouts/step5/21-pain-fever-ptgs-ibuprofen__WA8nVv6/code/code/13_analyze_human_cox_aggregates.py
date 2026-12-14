import pathlib
import pandas as pd

OUT = pathlib.Path('/app/analysis/outputs')
# Values transcribed from CPT-106-632-s008.pdf, Supplementary Table S1.
# Each value is a group median; no individual-patient observations are available.
rows = [
    ('placebo', 'TxB2', 166.9, 128.4, 167.1),
    ('partial_responder', 'TxB2', 146.4, 1.7, 17.6),
    ('complete_responder', 'TxB2', 160.7, 7.4, 10.9),
    ('placebo', 'PGE2', 23.9, 8.3, 4.1),
    ('partial_responder', 'PGE2', 15.8, 3.1, 2.1),
    ('complete_responder', 'PGE2', 18.3, 4.1, 12.4),
]
frame = pd.DataFrame(rows, columns=['group', 'analyte', 'baseline_median', 'post1_median', 'post2_median'])
frame['post1_percent_change'] = 100 * (frame.post1_median / frame.baseline_median - 1)
frame['post2_percent_change'] = 100 * (frame.post2_median / frame.baseline_median - 1)
frame['post1_ratio_to_baseline'] = frame.post1_median / frame.baseline_median
frame['post2_ratio_to_baseline'] = frame.post2_median / frame.baseline_median
frame.to_csv(OUT / 'human_ibuprofen_cox_aggregate_medians.csv', index=False)
comparisons = []
for analyte in ['TxB2', 'PGE2']:
    subset = frame.set_index(['group', 'analyte'])
    placebo1 = subset.loc[('placebo', analyte), 'post1_ratio_to_baseline']
    placebo2 = subset.loc[('placebo', analyte), 'post2_ratio_to_baseline']
    for group in ['partial_responder', 'complete_responder']:
        ratio1 = subset.loc[(group, analyte), 'post1_ratio_to_baseline']
        ratio2 = subset.loc[(group, analyte), 'post2_ratio_to_baseline']
        comparisons.append({
            'analyte': analyte,
            'group': group,
            'post1_ratio_of_ratios_vs_placebo': ratio1 / placebo1,
            'post1_additional_percent_suppression_vs_placebo': 100 * (1 - ratio1 / placebo1),
            'post2_ratio_of_ratios_vs_placebo': ratio2 / placebo2,
            'post2_additional_percent_suppression_vs_placebo': 100 * (1 - ratio2 / placebo2),
       })
pd.DataFrame(comparisons).to_csv(OUT / 'human_ibuprofen_cox_ratio_of_ratios.csv', index=False)
print('GROUP-MEDIAN DESCRIPTIVE CHANGES')
print(frame.to_string(index=False))
print('\nRATIO-OF-RATIOS DESCRIPTIVE COMPARISONS')
print(pd.DataFrame(comparisons).to_string(index=False))
