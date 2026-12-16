"""Independently fit NCATS Tox21 ADRB2 agonist raw qHTS measurements.

Only the directly deposited NCATS AID 1963593 is used. ChEMBL-imported assay
records retrieved during source discovery are excluded from all calculations.
"""
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path("/app")
OUT = ROOT / "analysis"
OBJECT = ROOT / "data" / "adrb2_qhts_salbutamol_sid144207998.json"
HEADER = OUT / "adrb2_qhts_header.txt"


def four_pl(x, bottom, top, log_ec50, hill):
    return bottom + (top - bottom) / (1 + 10 ** ((log_ec50 - x) * hill))


def fit_baseline_fixed(x, y):
    """Three-parameter logistic; zero is the normalized no-agonist response."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    x, y = x[order], y[order]

    def predict(p):
        log_ec50, top, hill = p
        return top / (1 + 10 ** ((log_ec50 - x) * hill))

    top0 = np.median(y[-min(3, len(y)):])
    mid = top0 / 2
    start = [x[np.argmin(np.abs(y - mid))], top0, 1]
    fit = optimize.least_squares(
        lambda p: predict(p) - y, start,
        bounds=([-9, 20, 0.2], [0, 150, 5]), max_nfev=5000,
    )
    log_ec50, top, hill = fit.x
    ss_res = np.sum(fit.fun ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    return {
        "EC50_uM": 10 ** log_ec50 * 1e6, "top": top, "hill": hill,
        "amplitude": top, "R2": 1 - ss_res / ss_tot,
        "n_points": len(x),
        "response_at_1uM": top / (1 + 10 ** (log_ec50 * hill)),
    }


def fit_curve(x, y):
    """Unweighted four-parameter logistic in log10 concentration units."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    x, y = x[order], y[order]
    bottom0 = np.median(y[: min(3, len(y))])
    top0 = np.median(y[-min(3, len(y)):])
    if not np.isfinite(bottom0) or not np.isfinite(top0) or top0 - bottom0 < 1:
        return None
    mid = (bottom0 + top0) / 2
    ec50_0 = x[np.argmin(np.abs(y - mid))]
    start = [bottom0, top0, ec50_0, 1.0]
    lower = [-100, 0, -9, 0.2]
    upper = [50, 200, 2, 5]
    # Keep initialization inside the physically plausible fit bounds.
    start = np.clip(start, np.asarray(lower) + 1e-6, np.asarray(upper) - 1e-6)
    fit = optimize.least_squares(
        lambda p: four_pl(x, *p) - y, start, bounds=(lower, upper),
        max_nfev=5000,
    )
    residual = fit.fun
    ss_res = np.sum(residual ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    bottom, top, log_ec50, hill = fit.x
    return {
        "bottom": bottom, "top": top, "log10_EC50_M": log_ec50,
        "EC50_uM": 10 ** log_ec50 * 1e6, "hill": hill,
        "amplitude": top - bottom, "R2": r2, "n_points": len(x),
        "response_at_1uM": four_pl(0, *fit.x),
    }


def main():
    obj = json.loads(OBJECT.read_text())
    data = {d["tid"]: next(iter(d["value"].values())) for d in obj["data"]}
    header = HEADER.read_text()
    # Result definitions are regular and map concentration/replicate to TIDs.
    pattern = re.compile(
        r'"tid": (\d+),\s*\n\s*"name": "Ratio-Activity at '
        r'([0-9.]+) uM-Replicate_(\d+)"'
    )
    mapping = []
    for match in pattern.finditer(header):
        tid, concentration, replicate = match.groups()
        mapping.append({
            "tid": int(tid), "concentration_uM": float(concentration),
            "replicate": int(replicate),
        })
    assert len(mapping) >= 156, f"Incomplete concentration map: {len(mapping)}"
    mapping = pd.DataFrame(mapping)
    mapping["response"] = mapping["tid"].map(data)
    raw = mapping.dropna(subset=["response"]).copy()
    raw.to_csv(OUT / "adrb2_qhts_salbutamol_raw_curves.tsv", sep="\t", index=False)

    fits = []
    fits_fixed = []
    raw_contrasts = []
    for replicate, group in raw.groupby("replicate"):
        group = group.sort_values("concentration_uM")
        if len(group) < 5:
            continue
        fit = fit_curve(np.log10(group["concentration_uM"].to_numpy() / 1e6),
                        group["response"].to_numpy())
        if fit is not None:
            fits.append({"replicate": replicate, **fit})
        fixed = fit_baseline_fixed(
            np.log10(group["concentration_uM"].to_numpy() / 1e6),
            group["response"].to_numpy(),
        )
        fits_fixed.append({"replicate": replicate, **fixed})
        low = group.loc[group["concentration_uM"] <= 0.00172, "response"]
        high = group.loc[group["concentration_uM"] >= 1.067, "response"]
        at_1 = group.loc[np.isclose(group["concentration_uM"], 1.067), "response"]
        raw_contrasts.append({
            "replicate": replicate, "low_mean": low.mean(),
            "high_mean": high.mean(), "high_minus_low": high.mean() - low.mean(),
            "n_low": len(low), "n_high": len(high),
            "response_at_1.067uM": at_1.iloc[0] if len(at_1) else np.nan,
        })
    fits = pd.DataFrame(fits)
    fits["QC_pass"] = (
        (fits["R2"] >= .8) & (fits["amplitude"] >= 20) & (fits["n_points"] >= 8)
    )
    fits.to_csv(OUT / "adrb2_qhts_salbutamol_independent_fits.tsv", sep="\t", index=False)
    fits_fixed = pd.DataFrame(fits_fixed)
    fits_fixed.to_csv(
        OUT / "adrb2_qhts_salbutamol_baseline_fixed_fits.tsv", sep="\t", index=False
    )
    contrasts = pd.DataFrame(raw_contrasts)
    contrasts.to_csv(OUT / "adrb2_qhts_salbutamol_raw_contrasts.tsv", sep="\t", index=False)

    def mean_ci(values):
        values = np.asarray(values, dtype=float)
        values = values[np.isfinite(values)]
        mean = values.mean()
        if len(values) < 2:
            return mean, np.nan, np.nan
        half = stats.t.ppf(.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
        return mean, mean - half, mean + half

    passed = fits[fits["QC_pass"]]
    summary = {
        "AID": 1963593,
        "SID": 144207998,
        "replicates_with_raw_curves": int(raw["replicate"].nunique()),
        "raw_points_total": int(len(raw)),
        "replicates_passing_R2_amplitude_points_QC": int(len(passed)),
        "QC_rule": "R2 >= 0.8; fitted amplitude >= 20 response units; >=8 observed concentrations",
    }
    for label, frame in [("all_replicates", fits), ("QC_pass_replicates", passed)]:
        for column in ["EC50_uM", "response_at_1uM", "amplitude", "hill", "R2"]:
            mean, lo, hi = mean_ci(frame[column])
            summary[f"{label}_{column}_mean"] = mean
            summary[f"{label}_{column}_CI95_low"] = lo
            summary[f"{label}_{column}_CI95_high"] = hi
        log_ec50 = np.log10(frame["EC50_uM"])
        gm = 10 ** log_ec50.mean()
        _, lo, hi = mean_ci(log_ec50)
        summary[f"{label}_geometric_mean_EC50_uM"] = gm
        summary[f"{label}_geometric_mean_EC50_CI95_low"] = 10 ** lo
        summary[f"{label}_geometric_mean_EC50_CI95_high"] = 10 ** hi
    for column in ["EC50_uM", "response_at_1uM", "amplitude", "hill", "R2"]:
        mean, lo, hi = mean_ci(fits_fixed[column])
        summary[f"baseline_fixed_{column}_mean"] = mean
        summary[f"baseline_fixed_{column}_CI95_low"] = lo
        summary[f"baseline_fixed_{column}_CI95_high"] = hi
    log_ec50 = np.log10(fits_fixed["EC50_uM"])
    gm = 10 ** log_ec50.mean()
    _, lo, hi = mean_ci(log_ec50)
    summary["baseline_fixed_geometric_mean_EC50_uM"] = gm
    summary["baseline_fixed_geometric_mean_EC50_CI95_low"] = 10 ** lo
    summary["baseline_fixed_geometric_mean_EC50_CI95_high"] = 10 ** hi
    for column in ["high_mean", "low_mean", "high_minus_low", "response_at_1.067uM"]:
        mean, lo, hi = mean_ci(contrasts[column])
        summary[f"all_raw_{column}_mean"] = mean
        summary[f"all_raw_{column}_CI95_low"] = lo
        summary[f"all_raw_{column}_CI95_high"] = hi
    (OUT / "adrb2_qhts_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print("\nFits:")
    print(fits.to_string(index=False))
    print("\nBaseline-fixed fits:")
    print(fits_fixed.to_string(index=False))
    print("\nRaw high/low contrasts:")
    print(contrasts.to_string(index=False))


if __name__ == "__main__":
    main()
