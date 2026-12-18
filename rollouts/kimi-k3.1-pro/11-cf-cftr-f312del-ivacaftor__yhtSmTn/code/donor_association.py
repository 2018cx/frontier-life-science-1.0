"""Donor-level association using entire numeric genotype columns."""
import json
from itertools import combinations
import numpy as np
from openpyxl import load_workbook
from scipy import stats

source = "analysis/data/jci.insight.148841.sdd1.xlsx"
ws = load_workbook(source, data_only=False)["Source Data for Figure 2"]
groups = {}
for col, name, last in [(2, "F312del/F508del", 9), (4, "F508del/WT", 9), (6, "WT/WT", 18)]:
    groups[name] = np.array([float(ws.cell(row, col).value) for row in range(7, last + 1)])
outputs = []
for first, second in [("F312del/F508del", "F508del/WT"), ("F312del/F508del", "WT/WT")]:
    x, y = groups[first], groups[second]
    pool = np.concatenate([x, y])
    result = stats.ttest_ind(x, y, equal_var=False)
    diffs = []
    for one_label in combinations(range(len(pool)), len(x)):
        mask = np.zeros(len(pool), dtype=bool)
        mask[list(one_label)] = True
        diffs.append(abs(pool[mask].mean() - pool[~mask].mean()))
    exact = float(np.mean(np.array(diffs) >= abs(x.mean() - y.mean()) - 1e-12))
    out = dict(first=first, second=second, n_first=len(x), n_second=len(y),
               mean_first=float(x.mean()), mean_second=float(y.mean()),
               mean_ratio=float(x.mean() / y.mean()), welch_p=float(result.pvalue),
               welch_df=float(result.df), permutation_two_sided_p=exact,
               n_permutations=len(diffs),
               anova_across_all_three_p=float(stats.f_oneway(*groups.values()).pvalue))
    print(json.dumps(out, indent=2))
    outputs.append(out)
with open("analysis/results/donor_tests.json", "w") as handle:
    json.dump(outputs, handle, indent=2)
