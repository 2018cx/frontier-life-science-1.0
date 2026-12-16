"""Replication check in the second NCATS salbutamol substance record."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from analyze_qhts import fit_baseline_fixed

ROOT = Path("/app")
OUT = ROOT / "analysis"


def mean_ci(values):
    values = np.asarray(values, dtype=float)
    mean = values.mean()
    half = stats.t.ppf(.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
    return mean, mean - half, mean + half


def main():
    obj = json.loads(
        (ROOT / "data" / "adrb2_qhts_salbutamol_sid170465034.json").read_text()
    )
    data = {d["tid"]: next(iter(d["value"].values())) for d in obj["data"]}
    curves = pd.read_csv(OUT / "adrb2_qhts_salbutamol_raw_curves.tsv", sep="\t")
    curves["response"] = curves["tid"].map(data)
    raw = curves.dropna(subset=["response"])
    raw.to_csv(OUT / "adrb2_qhts_second_substance_raw_curves.tsv", sep="\t", index=False)
    fits, contrasts = [], []
    for replicate, group in raw.groupby("replicate"):
        group = group.sort_values("concentration_uM")
        x = np.log10(group["concentration_uM"].to_numpy() / 1e6)
        y = group["response"].to_numpy()
        fits.append({"replicate": replicate, **fit_baseline_fixed(x, y)})
        low = group.loc[group["concentration_uM"] <= .00172, "response"]
        high = group.loc[group["concentration_uM"] >= 1.067, "response"]
        at1 = group.loc[np.isclose(group["concentration_uM"], 1.067), "response"]
        contrasts.append({
            "replicate": replicate, "low_mean": low.mean(), "high_mean": high.mean(),
            "high_minus_low": high.mean() - low.mean(),
            "response_at_1.067uM": at1.iloc[0],
        })
    fits = pd.DataFrame(fits)
    contrasts = pd.DataFrame(contrasts)
    fits.to_csv(OUT / "adrb2_qhts_second_substance_fits.tsv", sep="\t", index=False)
    contrasts.to_csv(OUT / "adrb2_qhts_second_substance_contrasts.tsv", sep="\t", index=False)
    summary = {"SID": obj["sid"], "replicates": len(fits), "raw_points": len(raw)}
    for col in ["EC50_uM", "response_at_1uM", "R2"]:
        mean, lo, hi = mean_ci(fits[col])
        summary.update({f"{col}_mean": mean, f"{col}_CI95_low": lo, f"{col}_CI95_high": hi})
    log_ec50 = np.log10(fits["EC50_uM"])
    _, lo, hi = mean_ci(log_ec50)
    summary["geometric_mean_EC50_uM"] = 10 ** log_ec50.mean()
    summary["geometric_mean_EC50_CI95_low"] = 10 ** lo
    summary["geometric_mean_EC50_CI95_high"] = 10 ** hi
    for col in ["high_mean", "low_mean", "high_minus_low", "response_at_1.067uM"]:
        mean, lo, hi = mean_ci(contrasts[col])
        summary.update({f"raw_{col}_mean": mean, f"raw_{col}_CI95_low": lo,
                        f"raw_{col}_CI95_high": hi})
    (OUT / "adrb2_qhts_second_substance_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))
    print(fits.to_string(index=False))
    print(contrasts.to_string(index=False))


if __name__ == "__main__":
    main()

