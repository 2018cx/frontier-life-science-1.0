#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm


OUT = Path("/app/analysis/integrated_genetics")
OUT.mkdir(parents=True, exist_ok=True)
UKB = pd.read_csv("/app/analysis/ukb_gera/region_summary.tsv", sep="\t")
FG = pd.read_csv("/app/analysis/finn_gen/region_summary.tsv", sep="\t")


def rsid_set(value):
    return set(str(value).split(","))


def fixed_effect(rows):
    beta = np.array([row["beta"] for row in rows], dtype=float)
    se = np.array([row["se"] for row in rows], dtype=float)
    weights = 1 / se**2
    beta_meta = float(np.sum(weights * beta) / np.sum(weights))
    se_meta = float(np.sqrt(1 / np.sum(weights)))
    p_meta = float(2 * norm.sf(abs(beta_meta / se_meta)))
    q_stat = float(np.sum(weights * (beta - beta_meta) ** 2))
    q_df = len(rows) - 1
    q_p = float(chi2.sf(q_stat, q_df)) if q_df > 0 else None
    return {
        "n_studies": len(rows),
        "beta_meta": beta_meta,
        "se_meta": se_meta,
        "or_meta": float(np.exp(beta_meta)),
        "p_meta": p_meta,
        "cochran_q": q_stat,
        "q_df": q_df,
        "q_p": q_p,
        "i2": max(0.0, (q_stat - q_df) / q_stat) if q_stat > 0 else 0.0,
    }


rows = []
for gene, rsid in [("CALCA", "rs1496162"), ("CALCRL", "rs11893893"), ("RAMP1", "rs1050785"), ("TRPM8", "rs4663983")]:
    ukb = UKB.loc[(UKB["gene_window"] == gene) & UKB["variant_id"].apply(lambda value: rsid in rsid_set(value))].iloc[0]
    base = {
        "gene_window": gene,
        "variant_id": rsid,
        "ukb_gera_effect_allele": ukb["effect_allele"],
        "ukb_gera_other_allele": ukb["other_allele"],
        "ukb_gera_or": ukb["odds_ratio"],
        "ukb_gera_p": ukb["p_value"],
        "ukb_gera_beta": np.log(ukb["odds_ratio"]),
        "ukb_gera_derived_se": ukb["derived_se_log_or"],
    }
    for pheno in ["G6_MIGRAINE", "G6_MIGRAINE_NO_AURA", "MIGRAINE_TRIPTAN"]:
        raw = pd.read_csv(f"/app/analysis/finn_gen/{pheno}__{gene}.raw.tsv", sep="\t")
        match = raw.loc[raw["rsids"].apply(lambda value: rsid in rsid_set(value))]
        if match.empty:
            row = dict(base)
            row.update({"finn_gen_phenotype": pheno, "present_in_finn_gen": False})
            rows.append(row)
            continue
        fg = match.iloc[0]
        if ukb["effect_allele"] == fg["alt"] and ukb["other_allele"] == fg["ref"]:
            beta_fg = fg["beta"]
            harmonization = "same_effect_allele"
        elif ukb["effect_allele"] == fg["ref"] and ukb["other_allele"] == fg["alt"]:
            beta_fg = -fg["beta"]
            harmonization = "swapped_to_ukb_effect_allele"
        else:
            beta_fg = np.nan
            harmonization = "allele_mismatch"
        row = dict(base)
        row.update({
            "finn_gen_phenotype": pheno,
            "present_in_finn_gen": True,
            "finn_gen_ref": fg["ref"],
            "finn_gen_alt": fg["alt"],
            "finn_gen_beta_original": fg["beta"],
            "finn_gen_se": fg["sebeta"],
            "finn_gen_p": fg["pval"],
            "finn_gen_af_alt": fg["af_alt"],
            "harmonization": harmonization,
            "finn_gen_beta_harmonized": beta_fg,
        })
        if np.isfinite(beta_fg):
            row.update(fixed_effect([
                {"beta": base["ukb_gera_beta"], "se": base["ukb_gera_derived_se"]},
                {"beta": beta_fg, "se": fg["sebeta"]},
            ]))
        rows.append(row)

result = pd.DataFrame(rows)
result.to_csv(OUT / "exact_variant_replication_and_meta.tsv", sep="\t", index=False)
print(result[["gene_window", "variant_id", "finn_gen_phenotype", "ukb_gera_p", "finn_gen_p", "harmonization", "finn_gen_beta_harmonized", "p_meta", "q_p"]].to_string(index=False), flush=True)
