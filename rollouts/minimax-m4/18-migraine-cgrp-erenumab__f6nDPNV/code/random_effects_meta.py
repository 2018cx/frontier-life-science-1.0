#!/usr/bin/env python3
"""DerSimonian-Laird two-study random-effects meta-analysis for MVP+UKB."""
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
meta = pd.read_csv(f"{OUT}/MVP_UKB_meta.all.tsv.gz", sep="\t")

rows = []
for gene, frame in meta.groupby("gene"):
    work = frame.copy()
    w1 = 1 / work["se_mvp"] ** 2
    w2 = 1 / work["se_ukb"] ** 2
    fixed = (w1 * work["log_or_mvp"] + w2 * work["log_or_ukb"]) / (w1 + w2)
    q = w1 * (work["log_or_mvp"] - fixed) ** 2 + w2 * (work["log_or_ukb"] - fixed) ** 2
    denominator = w1 + w2 - (w1 ** 2 + w2 ** 2) / (w1 + w2)
    tau2 = np.maximum(0, (q - 1) / denominator)
    wr1 = 1 / (work["se_mvp"] ** 2 + tau2)
    wr2 = 1 / (work["se_ukb"] ** 2 + tau2)
    work["beta_random"] = (wr1 * work["log_or_mvp"] + wr2 * work["log_or_ukb"]) / (wr1 + wr2)
    work["se_random"] = np.sqrt(1 / (wr1 + wr2))
    work["p_random"] = 2 * stats.norm.sf(np.abs(work["beta_random"] / work["se_random"]))
    work["tau2"] = tau2
    lead = work.loc[work["p_random"].idxmin()]
    rows.append(
        {
            "gene": gene,
            "n_variants": len(work),
            "lead_rsid": lead["rsid"],
            "lead_pos": int(lead["pos"]),
            "lead_p_random": lead["p_random"],
            "lead_beta_random": lead["beta_random"],
            "lead_se_random": lead["se_random"],
            "lead_tau2": lead["tau2"],
            "lead_p_fixed": lead["p_meta"],
            "lead_p_het": lead["p_het"],
            "lead_i2": lead["i2"],
            "n_p_random_lt_5e8": int((work["p_random"] < 5e-8).sum()),
        }
    )
    work.to_csv(f"{OUT}/MVP_UKB_random_effects.{gene}.tsv.gz", sep="\t", index=False, compression="gzip")

summary = pd.DataFrame(rows)
summary.to_csv(f"{OUT}/MVP_UKB_random_effects_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))

calca = pd.read_csv(f"{OUT}/MVP_UKB_random_effects.CALCA.tsv.gz", sep="\t")
print("\nCALCA random-effects at the four fixed-effect lead/tag variants")
print(calca[calca["rsid"].isin(["rs5242", "rs1496162", "rs10430834", "rs7930346"])][
    ["rsid", "p_mvp", "p_ukb", "p_meta", "p_random", "tau2", "i2"]
].to_string(index=False))
