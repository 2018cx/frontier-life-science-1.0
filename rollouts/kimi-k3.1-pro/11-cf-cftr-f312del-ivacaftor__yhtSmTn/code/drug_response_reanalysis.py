"""Descriptive reanalysis of VX-770 perturbation, plus explicit design checks."""
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy import stats

ROOT = Path(__file__).resolve().parent
wb = load_workbook(ROOT / "data" / "jci.insight.148841.sdd1.xlsx", data_only=False)
ws = wb["Source Data for Figure 5"]


def array(row):
    return np.array([ws.cell(row, col).value for col in range(2, 10)
                     if isinstance(ws.cell(row, col).value, (float, int))])


def exact_permutation(x, y):
    both = np.r_[x, y]
    observed = abs(y.mean() - x.mean())
    differences = []
    for idx in combinations(range(len(both)), len(y)):
        mask = np.zeros(len(both), dtype=bool)
        mask[list(idx)] = True
        differences.append(abs(both[mask].mean() - both[~mask].mean()))
    return np.mean(np.array(differences) >= observed - 1e-12)


rows, descriptions = [], []
for assay, rows_for, unit in [("amplitude", range(6, 11), "signed_current"),
                              ("open_probability", range(18, 23), "Po")]:
    all_groups = [array(r) for r in rows_for]
    control = all_groups[0]
    descriptions.append(dict(assay=assay, unit=unit,
                             one_way_anova_f=float(stats.f_oneway(*all_groups).statistic),
                             one_way_anova_p=float(stats.f_oneway(*all_groups).pvalue),
                             n_control=len(control)))
    for row in rows_for:
        values = array(row)
        test_result = stats.ttest_ind(values, control, equal_var=False)
        rows.append(dict(assay=assay, group=ws.cell(row, 1).value, cells=f"B{row}:I{row}",
                         n=len(values), mean=float(values.mean()), sd=float(values.std(ddof=1)),
                         sem=float(values.std(ddof=1) / np.sqrt(len(values))),
                         delta_from_control=float(values.mean() - control.mean()),
                         fold_change_signed=float(values.mean() / control.mean()),
                         welch_vs_control_p=float(test_result.pvalue),
                         student_vs_control_p=float(stats.ttest_ind(values, control, equal_var=True).pvalue),
                         exact_permutation_p=float(exact_permutation(values, control)) if len(values) == len(control) else "",
                         record_labeling="separate numbered records, not established paired cells"))
        if 10 * row == 220 or row == 10:
            # Welch CI for comparing control with 10 uM gives direct finite-sample effect bounds.
            delta = values.mean() - control.mean()
            se = np.sqrt(values.var(ddof=1) / len(values) + control.var(ddof=1) / len(control))
            df = se ** 4 / ((values.var(ddof=1) / len(values)) ** 2 / (len(values) - 1) +
                            (control.var(ddof=1) / len(control)) ** 2 / (len(control) - 1))
            interval = (delta - stats.t.ppf(.975, df) * se, delta + stats.t.ppf(.975, df) * se)
            rows[-1]["welch95CI_vs_control"] = list(interval)
            rows[-1]["welch_df"] = float(df)
            pooled_var = ((len(control) - 1) * control.var(ddof=1) + (len(values) - 1) * values.var(ddof=1)) / (len(control) + len(values) - 2)
            pooled_se = np.sqrt(pooled_var * (1 / len(control) + 1 / len(values)))
            crit = stats.t.ppf(.975, len(control) + len(values) - 2)
            rows[-1]["pooled95CI_vs_control"] = [float(delta - crit * pooled_se), float(delta + crit * pooled_se)]
with (ROOT / "results" / "drug_response_tests.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]) + ["welch95CI_vs_control", "welch_df", "pooled95CI_vs_control"])
    writer.writeheader()
    writer.writerows(rows)
with (ROOT / "results" / "drug_anova.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(descriptions[0]))
    writer.writeheader()
    writer.writerows(descriptions)
print("ANOVA", descriptions)
for row in rows:
    if "10 uM" in row["group"]:
        print("10 uM", row)
