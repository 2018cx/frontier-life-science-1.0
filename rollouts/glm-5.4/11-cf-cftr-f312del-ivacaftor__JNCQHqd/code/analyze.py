#!/usr/bin/env python3
"""Recalculate CFTR F312del and ivacaftor effects from raw workbook cells.

No cached formula results are used. The script reads numeric input cells only.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

ROOT = Path("/app")
BOOK = ROOT / "data/jci.insight.148841.sdd1.xlsx"
OUT = ROOT / "analysis"
wb = load_workbook(BOOK, data_only=False)
results = {}
tables = {}


def values(sheet, row, cols=range(2, 10)):
    """Read observation cells, excluding blank cells and cached formula columns."""
    ws = wb[sheet]
    return np.array([
        float(ws.cell(row, c).value)
        for c in cols
        if isinstance(ws.cell(row, c).value, (int, float))
    ], dtype=float)


def describe(x):
    x = np.asarray(x)
    n = len(x)
    mean = x.mean()
    sd = x.std(ddof=1)
    se = sd / np.sqrt(n)
    tcrit = stats.t.ppf(0.975, n - 1)
    return {
        "n": n, "mean": mean, "sd": sd, "sem": se,
        "ci95_low": mean - tcrit * se, "ci95_high": mean + tcrit * se,
        "median": np.median(x), "min": x.min(), "max": x.max(),
    }


def contrast(a, b):
    """F312del (a) minus comparator (b), with Welch and Student analyses."""
    a, b = np.asarray(a), np.asarray(b)
    welch = stats.ttest_ind(a, b, equal_var=False)
    student = stats.ttest_ind(a, b, equal_var=True)
    diff = a.mean() - b.mean()
    ratio = a.mean() / b.mean()
    out = {
        "difference": diff,
        "ratio": ratio,
        "percent_difference": 100 * (ratio - 1),
        "welch_p": welch.pvalue,
        "welch_df": welch.df,
        "welch_ci95": list(welch.confidence_interval(0.95)),
        "student_p": student.pvalue,
        "student_ci95": list(student.confidence_interval(0.95)),
    }
    # Nonparametric bootstrap interval for the ratio of independent observations.
    rng = np.random.default_rng(148841)
    boot_a = rng.choice(a, size=(50000, len(a)), replace=True)
    boot_b = rng.choice(b, size=(50000, len(b)), replace=True)
    boot_ratio = boot_a.mean(axis=1) / boot_b.mean(axis=1)
    out["ratio_bootstrap_ci95"] = list(np.quantile(boot_ratio, [0.025, 0.975]))
    return out


# Figure 2: donor-level values, each already averaging four technical replicates.
# Rows are donors; columns B, D and F are the three genotypes.
def column_values(sheet, col, rows):
    ws = wb[sheet]
    return np.array([
        float(ws.cell(r, col).value) for r in rows
        if isinstance(ws.cell(r, col).value, (int, float))
    ])


fig2 = {
    "F312del/F508del": column_values("Source Data for Figure 2", 2, range(7, 10)),
    "F508del/WT": column_values("Source Data for Figure 2", 4, range(7, 10)),
    "WT/WT": column_values("Source Data for Figure 2", 6, range(7, 19)),
}
results["figure2"] = {
    "unit": "individual donor; each value is the mean of four technical replicates",
    "quantity_unit": "mean Delta Isc (uA)",
    "groups": {k: describe(v) for k, v in fig2.items()},
    "one_way_anova_p": stats.f_oneway(*fig2.values()).pvalue,
    "F312del_F508del_vs_F508del_WT": contrast(
        fig2["F312del/F508del"], fig2["F508del/WT"]
    ),
}

# Figure 4: independent recorded units as labelled in the workbook. Pairing is
# not assumed because no pair identifiers or repeated-measures design are given.
fig4_specs = {
    "current_amplitude": (6, 7, "source-sheet current units"),
    "Po": (15, 16, "dimensionless"),
    "MBD": (24, 25, "source-sheet MBD units"),
    "IBI": (33, 34, "source-sheet IBI units"),
}
results["figure4"] = {}
for name, (wt_row, del_row, unit) in fig4_specs.items():
    wt = values("Source Data for Figure 4", wt_row)
    mutant = values("Source Data for Figure 4", del_row)
    results["figure4"][name] = {
        "observation_unit": "one recorded unit; workbook does not state whether cell or patch",
        "quantity_unit": unit,
        "WT": describe(wt), "F312del": describe(mutant),
        "F312del_minus_WT": contrast(mutant, wt),
    }
    tables[f"figure4_{name}"] = pd.DataFrame({
        "construct": ["WT"] * len(wt) + ["F312del"] * len(mutant),
        "recorded_unit": list(range(1, len(wt) + 1)) + list(range(1, len(mutant) + 1)),
        "value": np.r_[wt, mutant],
    })
# Holm sensitivity analysis across the four channel endpoints.
holm = multipletests(
    [results["figure4"][k]["F312del_minus_WT"]["welch_p"]
     for k in fig4_specs], method="holm"
)[1]
for i, name in enumerate(fig4_specs):
    results["figure4"][name]["F312del_minus_WT"]["holm_p_across_four_endpoints"] = holm[i]
    tables[f"figure4_{name}"] = pd.DataFrame({
        "construct": ["WT"] * len(wt) + ["F312del"] * len(mutant),
        "recorded_unit": list(range(1, len(wt) + 1)) + list(range(1, len(mutant) + 1)),
        "value": np.r_[wt, mutant],
    })

# Figure 5: independent group summaries and comparisons with the no-drug control.
doses = ["Control", "10 nM", "100 nM", "1 uM", "10 uM"]
dose_rows = [6, 7, 8, 9, 10]
po_rows = [18, 19, 20, 21, 22]
fig5_groups = {}
for name, rows, unit in [
    ("current_amplitude", dose_rows, "source-sheet current units"),
    ("Po", po_rows, "dimensionless"),
]:
    groups = [values("Source Data for Figure 5", r) for r in rows]
    fig5_groups[name] = groups
    anova = stats.f_oneway(*groups)
    dun = stats.dunnett(*groups[1:], control=groups[0])
    dun_ci = dun.confidence_interval(0.95)
    comparisons = {}
    for i, dose in enumerate(doses[1:], start=1):
        c = contrast(groups[i], groups[0])
        comparisons[dose] = {
            "n": len(groups[i]),
            "difference_from_control": c["difference"],
            "welch_ci95": c["welch_ci95"],
            "welch_p": c["welch_p"],
            "dunnett_simultaneous_ci95": [dun_ci.low[i - 1], dun_ci.high[i - 1]],
            "dunnett_adjusted_p": dun.pvalue[i - 1],
        }
    results["figure5_" + name] = {
        "quantity_unit": unit,
        "observation_unit": "one recorded unit; no pair IDs across dose groups",
        "groups": {d: describe(x) for d, x in zip(doses, groups)},
        "one_way_anova_p": anova.pvalue,
        "dose_vs_control": comparisons,
    }
    for i, (dose, group) in enumerate(zip(doses, groups)):
        tables[f"figure5_{name}_{i}"] = pd.DataFrame({
            "dose": dose, "recorded_unit": range(1, len(group) + 1), "value": group
        })

# Figure 6A processing ratios; F508del is the processing-defective control.
f312 = values("Source Data for Figure 6A", 6, range(2, 5))
f508 = values("Source Data for Figure 6A", 7, range(2, 5))
wt = values("Source Data for Figure 6A", 8, range(2, 5))
dun = stats.dunnett(f312, f508, control=wt)
dun_ci = dun.confidence_interval(0.95)
results["figure6A_HEK293"] = {
    "quantity": "Band C / (Band C + Band B), normalized to Na+/K+ ATPase",
    "observation_unit": "one independent transfection; n=3 per construct",
    "groups": {k: describe(v) for k, v in {
        "F312del": f312, "F508del": f508, "WT": wt
    }.items()},
    "F312del_vs_WT": contrast(f312, wt),
    "F312del_vs_WT_dunnett_adjusted_p": dun.pvalue[0],
    "F312del_vs_WT_dunnett_ci95": [dun_ci.low[0], dun_ci.high[0]],
    "F508del_vs_WT_dunnett_adjusted_p": dun.pvalue[1],
    "F508del_vs_WT_dunnett_ci95": [dun_ci.low[1], dun_ci.high[1]],
}
wt_s = values("Source Data for Figure 6A", 21, range(2, 5))
c1 = values("Source Data for Figure 6A", 22, range(2, 5))
c2 = values("Source Data for Figure 6A", 23, range(2, 5))
dun = stats.dunnett(c1, c2, control=wt_s)
dun_ci = dun.confidence_interval(0.95)
results["figure6A_CFBE"] = {
    "quantity": "Band C / (Band C + Band B), normalized to Na+/K+ ATPase",
    "observation_unit": "one independent sample per stable cell line; n=3 per line",
    "groups": {k: describe(v) for k, v in {
        "WT": wt_s, "F312del_C1": c1, "F312del_C2": c2
    }.items()},
    "clone_comparisons_vs_WT": {
        name: {
            "difference": x.mean() - wt_s.mean(),
            "dunnett_adjusted_p": dun.pvalue[i],
            "dunnett_simultaneous_ci95": [dun_ci.low[i], dun_ci.high[i]],
        } for i, (name, x) in enumerate([("C1", c1), ("C2", c2)])
    },
}

# Figure 6B qPCR: four biological columns, three technical Ct measurements each.
ws = wb["Source Data for Figure 6B"]
ct = np.array([[ws.cell(r, c).value for c in range(2, 6)]
               for r in range(4, 13)], dtype=float)
qpcr = {}
for primer, rows in [("CFTR2", slice(0, 3)), ("CFTR5", slice(3, 6))]:
    delta_ct = ct[rows].mean(axis=0) - ct[6:9].mean(axis=0)
    expr = np.power(2.0, -delta_ct)
    qpcr[primer] = {
        "delta_ct_by_biological_replicate": delta_ct.tolist(),
        "expression_2^-dCt_by_biological_replicate": expr.tolist(),
        "expression_mean_of_replicates": describe(expr),
        "expression_2^-mean_deltaCt": np.power(2.0, -delta_ct.mean()),
    }
results["figure6B_qPCR"] = {
    "observation_unit": "four biological samples; each Ct value below is the mean of three technical rows",
    "input_unit": "Ct",
    "reference": "HPRT1",
    "primers": qpcr,
}

# Figure 6B raw functional observations, kept separate by clone.
def rows_values(row_start, row_stop):
    return np.array([
        float(ws.cell(r, 3).value)
        for r in range(row_start, row_stop + 1)
        if isinstance(ws.cell(r, 3).value, (int, float))
    ])


isc = {
    "F312del_C1": rows_values(57, 68),
    "F312del_C2": rows_values(70, 73),
    "F508del_C1": rows_values(75, 77),
    "F508del_C2": rows_values(79, 82),
    "WT": rows_values(84, 87),
}
results["figure6B_Isc"] = {
    "observation_unit": "one Isc measurement; clone lines are not pooled",
    "quantity_unit": "uA/cm2",
    "groups": {k: describe(v) for k, v in isc.items()},
    "F312del_C2_raw_ratio_to_WT": isc["F312del_C2"].mean() / isc["WT"].mean(),
    "F312del_C1_raw_ratio_to_WT": isc["F312del_C1"].mean() / isc["WT"].mean(),
    "caution": "raw clone ratios are expression-confounded; no WT Ct observations are supplied",
}

# Sanity checks on observation counts and two exactly reproducible workbook
# labels. Other label discrepancies are retained as results, not forced to match.
checks = {
    "figure2_anova_matches_0.2620": np.isclose(
        results["figure2"]["one_way_anova_p"], 0.2620, atol=0.0001),
    "figure4_IBI_student_matches_0.0171": np.isclose(
        results["figure4"]["IBI"]["F312del_minus_WT"]["student_p"], 0.0171,
        rtol=0.01),
    "figure5_current_anova_matches_0.564": np.isclose(
        results["figure5_current_amplitude"]["one_way_anova_p"], 0.564,
        atol=0.001),
    "figure2_group_sizes_3_3_12": [len(x) for x in fig2.values()] == [3, 3, 12],
    "figure4_Po_group_sizes_8_8": [
        results["figure4"]["Po"][k]["n"] for k in ["WT", "F312del"]
    ] == [8, 8],
}
assert all(checks.values()), checks
results["extraction_checks"] = checks

# Save machine-readable results and observation-level tables.
def jsonable(x):
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return jsonable(x.tolist())
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    return x


(OUT / "results.json").write_text(json.dumps(jsonable(results), indent=2))
with pd.ExcelWriter(OUT / "recalculated_observations.xlsx") as writer:
    for name, frame in tables.items():
        frame.to_excel(writer, sheet_name=name, index=False)
    pd.DataFrame([
        {"construct": k, "individual": i + 1, "mean_delta_Isc_uA": v}
        for k, a in fig2.items() for i, v in enumerate(a)
    ]).to_excel(writer, sheet_name="figure2", index=False)
    pd.DataFrame(ct, columns=["biological_1", "biological_2", "biological_3", "biological_4"]).to_excel(
        writer, sheet_name="figure6B_Ct_inputs", index=False)
    pd.DataFrame([
        {"clone": k, "measurement": i + 1, "Isc_uA_cm2": v}
        for k, a in isc.items() for i, v in enumerate(a)
    ]).to_excel(writer, sheet_name="figure6B_Isc", index=False)

# Raw-data figure: disease comparison and drug dose-response.
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), constrained_layout=True)
po = results["figure4"]["Po"]
for ax, groups, title, ylabel in [
    (axes[0], [values("Source Data for Figure 4", 15), values("Source Data for Figure 4", 16)],
     "A  F312del lowers open probability", "Open probability"),
    (axes[1], fig5_groups["Po"], "B  Ivacaftor on F312del Po", "Open probability"),
    (axes[2], fig5_groups["current_amplitude"], "C  Ivacaftor on F312del current", "Current amplitude (sheet units)"),
]:
    for i, group in enumerate(groups):
        x = np.full(len(group), i) + np.linspace(-0.12, 0.12, len(group))
        ax.scatter(x, group, s=22, alpha=0.65, color=["#0072B2", "#D55E00"][i % 2] if len(groups) == 2 else "#0072B2")
        d = describe(group)
        ax.errorbar(i, d["mean"], yerr=[[d["mean"] - d["ci95_low"]], [d["ci95_high"] - d["mean"]]],
                    fmt="D", color="black", ms=5, capsize=4, lw=1.2)
    labels = ["WT", "F312del"] if len(groups) == 2 else ["0", "10 nM", "100 nM", "1 µM", "10 µM"]
    ax.set_xticks(range(len(groups)), labels, rotation=25 if len(groups) > 2 else 0)
    ax.set_title(title, loc="left", fontsize=10)
    ax.set_ylabel(ylabel)
axes[1].set_xlabel("Ivacaftor (VX-770)")
axes[2].set_xlabel("Ivacaftor (VX-770)")
fig.savefig(OUT / "functional_data.png", dpi=180)
plt.close(fig)

print(json.dumps(jsonable(results), indent=2))
