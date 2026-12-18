"""Rigid extraction of observations; workbook result cells are never used as inputs."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "data" / "jci.insight.148841.sdd1.xlsx"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
SHA = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
wb = load_workbook(SOURCE, data_only=False, read_only=False)


def numeric(ws, row, columns=range(2, 10)):
    values, cells = [], []
    for col in columns:
        cell = ws.cell(row, col)
        if isinstance(cell.value, (float, int)):
            cells.append(cell.coordinate)
            values.append(float(cell.value))
        else:
            assert cell.data_type != "f", "formula results excluded"
    return np.asarray(values), cells


def descriptor(ws, row, columns, group, assay, unit):
    values, cells = numeric(ws, row, columns)
    return dict(sheet=ws.title, cells=",".join(cells), group=group,
                assay=assay, unit=unit, n_recorded=len(values),
                mean=values.mean(), sd_sample=values.std(ddof=1),
                sem=values.std(ddof=1) / np.sqrt(len(values)),
                values=";".join(f"{value:.15g}" for value in values))


rows = []
ws = wb["Source Data for Figure 4"]
for label, row, unit in [("WT", 6, "signed_current"), ("F312del", 7, "signed_current"),
                         ("WT", 15, "open_probability"), ("F312del", 16, "open_probability"),
                         ("WT", 24, "mean_burst_duration"), ("F312del", 25, "mean_burst_duration"),
                         ("WT", 33, "interburst_interval"), ("F312del", 34, "interburst_interval")]:
    rows.append(descriptor(ws, row, range(2, 10), label, f"Fig4_row{row}", unit))
ws = wb["Source Data for Figure 5"]
for row in range(6, 11):
    rows.append(descriptor(ws, row, range(2, 10), ws.cell(row, 1).value, "ivacaftor_amplitude", "signed_current"))
for row in range(18, 23):
    rows.append(descriptor(ws, row, range(2, 10), ws.cell(row, 1).value, "ivacaftor_open_probability", "open_probability"))
ws = wb["Source Data for Figure 6A"]
for row in [6, 7, 8, 21, 22, 23]:
    rows.append(descriptor(ws, row, range(2, 5), ws.cell(row, 1).value, "band_C_fraction", "relative_normalized_ratio"))
ws = wb["Source Data for Figure 2"]
donors = {}
for col, group in [(2, "F312del/F508del"), (4, "F508del/WT"), (6, "WT/WT")]:
    end_row = 10 if col == 2 else 11 if col == 4 else 19
    vals, cells = zip(*(numeric(ws, row, [col]) for row in range(7, end_row)
                        if numeric(ws, row, [col])[1]))
    vals = np.concatenate(list(vals))
    cells = ";".join(c[0] for c in cells if c)
    donors[group] = vals
    rows.append(dict(sheet=ws.title, cells=",".join(cells), group=group,
                     assay="donor_mean_delta_Isc", unit="uA", n_recorded=len(vals),
                     mean=vals.mean(), sd_sample=vals.std(ddof=1),
                     sem=vals.std(ddof=1) / np.sqrt(len(vals)),
                     values=";".join(f"{v:.15g}" for v in vals)))
with (OUT / "workbook_observations.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)


def test_row(x, y, label):
    result = dict(comparison=label, n_wt=len(x), n_variant=len(y),
                  mean_wt=x.mean(), mean_variant=y.mean(),
                  ratio_variant_wt=y.mean() / x.mean(),
                  student_p=stats.ttest_ind(y, x, equal_var=True).pvalue,
                  welch_p=stats.ttest_ind(y, x, equal_var=False).pvalue,
                  permutation_two_sided_p=None)
    if len(x) + len(y) <= 16:
        from itertools import combinations
        combined = np.concatenate([x, y])
        observed = abs(y.mean() - x.mean())
        diffs = []
        for idx in combinations(range(len(combined)), len(y)):
            mask = np.zeros(len(combined), dtype=bool)
            mask[list(idx)] = True
            diffs.append(abs(combined[mask].mean() - combined[~mask].mean()))
        result["permutation_two_sided_p"] = np.mean(np.asarray(diffs) >= observed - 1e-13)
    return result


comparisons = []
ws = wb["Source Data for Figure 4"]
for label, (wt_row, variant_row) in {"current_amplitude": (6, 7), "open_probability": (15, 16),
                                    "mean_burst_duration": (24, 25), "interburst_interval": (33, 34)}.items():
    x, _ = numeric(ws, wt_row)
    y, _ = numeric(ws, variant_row)
    comparisons.append(test_row(x, y, label))
ws = wb["Source Data for Figure 6A"]
for label, (variant_row, wt_row) in {"HEK_band_C_fraction": (6, 8),
                                    "CFBE_clone_1_band_C_fraction": (22, 21),
                                    "CFBE_clone_2_band_C_fraction": (23, 21)}.items():
    y, _ = numeric(ws, variant_row, [2, 3, 4])
    x, _ = numeric(ws, wt_row, [2, 3, 4])
    comparisons.append(test_row(x, y, label))
# Familwise adjustment: the primary analyses are seven mutation/comparator pairs.
adjusted = multipletests([row["student_p"] for row in comparisons], method="holm")
for row, p_adjusted in zip(comparisons, adjusted[1]):
    row["holm_7_pair_p"] = float(p_adjusted)
with (OUT / "variant_tests.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(comparisons[0]))
    writer.writeheader()
    writer.writerows(comparisons)


ws = wb["Source Data for Figure 6B"]
clone_ranges = {"F312del_clone1": range(57, 69), "F312del_clone2": range(70, 74),
                "F508del_clone1": range(75, 78), "F508del_clone2": range(79, 83),
                "WT_clone1": range(84, 88)}
annotated_clone_means = {"F312del_clone1": (57, 4), "F312del_clone2": (70, 4),
                         "F508del_clone1": (75, 4), "F508del_clone2": (79, 4),
                         "WT_clone1": (84, 4)}
for label, (annotated_row, column) in annotated_clone_means.items():
    values = [float(ws.cell(r, 3).value) for r in clone_ranges[label]]
    observed = float(ws.cell(annotated_row, column).value)
    print("CELL_AUDIT", label, "raw mean", np.mean(values), "listed mean", observed,
          "difference", observed - np.mean(values))
cell_rows = []
for label, indices in clone_ranges.items():
    x = np.array([float(ws.cell(i, 3).value) for i in indices])
    cell_rows.append({"clone": label, "current_cells": ",".join(f"C{i}" for i in indices),
                      "n_recorded": len(x), "mean_delta_isc_uA_cm2": x.mean(),
                      "sd_sample": x.std(ddof=1), "sem": x.std(ddof=1) / np.sqrt(len(x))})
with (OUT / "cell_line_current.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(cell_rows[0]))
    writer.writeheader()
    writer.writerows(cell_rows)


qpcr, biological = [], []
for col in range(2, 6):
    hprt = [float(ws.cell(row, col).value) for row in range(10, 13)]
    by_primer = {}
    for primer, start in [("CFTR2", 4), ("CFTR5", 7)]:
        ct = [float(ws.cell(start + offset, col).value) for offset in range(3)]
        delta = [a - b for a, b in zip(ct, hprt)]
        relative = [2 ** -value for value in delta]
        by_primer[primer] = (delta, relative)
        for i, (ct_i, hprt_i, delta_i, relative_i) in enumerate(zip(ct, hprt, delta, relative), 1):
            qpcr.append(dict(batch_column=ws.cell(1, col).column_letter, primer=primer,
                             technical_replicate=i, cftr_ct=ct_i, hprt1_ct=hprt_i,
                             delta_ct=delta_i, relative_2_neg_delta_ct=relative_i))
    dc = np.array(by_primer["CFTR2"][0] + by_primer["CFTR5"][0])
    biological.append(dict(batch_column=ws.cell(1, col).column_letter, n_observations=6,
                           mean_delta_ct=dc.mean(), relative_from_mean_delta_ct=2 ** -dc.mean()))
qpcr_means = np.array([row["relative_from_mean_delta_ct"] for row in biological])
with (OUT / "qpcr_observational_rows.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(qpcr[0]))
    writer.writeheader()
    writer.writerows(qpcr)
with (OUT / "qpcr_by_batch.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(biological[0]))
    writer.writeheader()
    writer.writerows(biological)


groups = {label: np.array([float(ws.cell(i, 3).value) for i in inds]) for label, inds in clone_ranges.items()}
f312 = np.concatenate([groups["F312del_clone1"], groups["F312del_clone2"]])
f508 = np.concatenate([groups["F508del_clone1"], groups["F508del_clone2"]])
extra = {"source_sha256": SHA,
         "qpcr_batch_mean_from_delta_ct": float(qpcr_means.mean()),
         "qpcr_batch_sd": float(qpcr_means.std(ddof=1)),
         "qpcr_descriptive_mean_over_24_rows": float(np.mean([row["relative_2_neg_delta_ct"] for row in qpcr])),
         "qpcr_n_is_4_relative_qpcr_bases_not_24_independent": True,
         "current_F312del_vs_F508del_student_p": float(stats.ttest_ind(f312, f508, equal_var=True).pvalue),
         "current_F312del_vs_F508del_welch_p": float(stats.ttest_ind(f312, f508, equal_var=False).pvalue),
         "current_clone_noise_pseudoreplication_warning": True}
with (OUT / "derived_summary.json").open("w") as handle:
    json.dump(extra, handle, indent=2)
    handle.write("\n")


print("INPUT", SOURCE, "SHA256", SHA)
print("VARIANT TESTS")
for row in comparisons:
    print(row)
print("CELL CURRENT")
for row in cell_rows:
    print(row)
print("qPCR")
for row in biological:
    print(row)
print("SUMMARY", extra)
print("ANOVA F312del vs WT: use tests above; additional single-channel tests show exact replication caveat.")
print("Here reporting all pair contrasts used to assess the channel phenotype.")

# No supplied mRNA-to-percent-WT annotation is accepted here.
raw_current = {}
for label, indices in clone_ranges.items():
    current = [float(ws.cell(i, 3).value) for i in indices]
    wt_current = [float(ws.cell(i, 3).value) for i in clone_ranges["WT_clone1"]]
    raw_current[label] = {"n": len(current), "mean_Isc_uA_cm2": float(np.mean(current)),
                          "raw_ratio_to_WT_clone_mean_Isc": float(np.mean(current) / np.mean(wt_current))}
extra["raw_cell_current_comparisons"] = raw_current
extra["mean_clone_F312del_over_mean_clone_F508del"] = float(
    np.mean([raw_current["F312del_clone1"]["mean_Isc_uA_cm2"], raw_current["F312del_clone2"]["mean_Isc_uA_cm2"]]) /
    np.mean([raw_current["F508del_clone1"]["mean_Isc_uA_cm2"], raw_current["F508del_clone2"]["mean_Isc_uA_cm2"]]))
with (OUT / "derived_summary.json").open("w") as handle:
    json.dump(extra, handle, indent=2)
    handle.write("\n")
print("RAW_CELL_CURRENT", raw_current, "F312_vs_F508_clone_mean_ratio", extra["mean_clone_F312del_over_mean_clone_F508del"])
