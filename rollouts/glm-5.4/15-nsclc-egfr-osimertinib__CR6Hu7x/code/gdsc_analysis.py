"""Target-drug link (cellular selectivity): GDSC2 fitted dose-response for osimertinib (DRUG_ID 1919), erlotinib (1168)
and gefitinib (1010) across Sanger cell lines, joined to EGFR status from DepMap 24Q4 somatic calls (via SangerModelID).
Also includes control compounds. Outputs: /app/analysis/tables/gdsc_*.csv, figures/gdsc_osimertinib.png"""
import io, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
RAW = "/app/data/raw/gdsc"; TAB = "/app/analysis/tables"; FIG = "/app/analysis/figures"
log = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n")
def cliff_delta(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return 2 * sum(((x > b).sum() + 0.5 * (x == b).sum()) for x in a) / (len(a) * len(b)) - 1

g = pd.read_csv(f"{RAW}/GDSC2_fitted_dose_response_24Jul22.csv")
cpd = pd.read_csv(f"{RAW}/screened_compounds_rel_8.4.csv", header=None, names=["DRUG_ID", "Source", "DRUG_NAME", "Synonyms", "PUTATIVE_TARGET", "PATHWAY"])
status = pd.read_csv(f"{TAB}/depmap_model_egfr_status.csv")
sid2status = status.drop_duplicates("SangerModelID").set_index("SangerModelID")[["EGFR_status", "OncotreeCode", "OncotreeLineage", "OncotreePrimaryDisease"]]
g = g.join(sid2status, on="SANGER_MODEL_ID")
P("GDSC2 rows", len(g), "cell lines", g.SANGER_MODEL_ID.nunique(), "| osimertinib rows:", (g.DRUG_ID == 1919).sum())
oso = g[g.DRUG_ID == 1919]
P("osimertinib dose range (uM):", oso.MIN_CONC.min(), "-", oso.MAX_CONC.max())
P("osimertinib lines with EGFR status:", oso.EGFR_status.value_counts(dropna=False).to_dict())
P("  lung lines by disease:", oso[oso.OncotreeLineage == "Lung"].OncotreePrimaryDisease.value_counts().to_dict())
act = oso.EGFR_status.isin(["L858R", "exon19del", "other_activating_missense", "exon20ins"])
rows = []
for drug_id, name in [(1919, "osimertinib"), (1168, "erlotinib"), (1010, "gefitinib")]:
    d = g[g.DRUG_ID == drug_id]
    for scope, sc in [("all lines", d), ("lung adenocarcinoma", d[d.OncotreeCode == "LUAD"]), ("lung, non-LUAD", d[(d.OncotreeLineage == "Lung") & (d.OncotreeCode != "LUAD")]), ("non-lung", d[d.OncotreeLineage != "Lung"])]:
        a = sc[sc.EGFR_status.isin(["L858R", "exon19del", "other_activating_missense", "exon20ins"])].dropna(subset=["AUC"])
        b = sc[sc.EGFR_status == "WT"].dropna(subset=["AUC"])
        if len(a) == 0 or len(b) == 0: continue
        rows.append(dict(drug=name, scope=scope, n_egfr_mut=len(a), n_wt=len(b), median_auc_mut=round(a.AUC.median(), 3), median_auc_wt=round(b.AUC.median(), 3),
                         median_ln_ic50_mut=round(a.LN_IC50.median(), 2), median_ln_ic50_wt=round(b.LN_IC50.median(), 2),
                         fold_potency_selectivity_wt_over_mut=round(float(np.exp(b.LN_IC50.median() - a.LN_IC50.median())), 1),
                         cliffs_delta_auc=round(cliff_delta(a.AUC, b.AUC), 3), mannwhitney_auc_p=stats.mannwhitneyu(a.AUC, b.AUC, alternative="two-sided").pvalue,
                         frac_mut_auc_below_0_3=round((a.AUC < 0.3).mean(), 3), frac_wt_auc_below_0_3=round((b.AUC < 0.3).mean(), 3)))
res = pd.DataFrame(rows); res.to_csv(f"{TAB}/gdsc_egfr_inhibitors_mutant_vs_wt.csv", index=False)
P(res.to_string())

# control compounds in GDSC2 that do not target EGFR: compare EGFR-mutant vs WT lung lines
# control compounds: the 8 most widely screened GDSC2 drugs whose annotated target is not EGFR, in lung lines
lung = g[(g.OncotreeLineage == "Lung") & g.PUTATIVE_TARGET.notna()]
ctrl_ids = lung[~lung.PUTATIVE_TARGET.str.contains("EGFR")].groupby("DRUG_ID").SANGER_MODEL_ID.nunique().sort_values(ascending=False).head(8).index
ctrl = lung[lung.DRUG_ID.isin(ctrl_ids)]
names = cpd.set_index("DRUG_ID").DRUG_NAME.to_dict()
crows = []
for drug_id, d in ctrl.groupby("DRUG_ID"):
    a = d[d.EGFR_status.isin(["L858R", "exon19del"])].dropna(subset=["AUC"]); b = d[d.EGFR_status == "WT"].dropna(subset=["AUC"])
    if len(a) >= 3 and len(b) >= 5:
        crows.append(dict(drug_id=drug_id, drug=names.get(drug_id, ""), target=d.PUTATIVE_TARGET.iloc[0], n_mut=len(a), n_wt=len(b),
                          median_auc_mut=round(a.AUC.median(), 3), median_auc_wt=round(b.AUC.median(), 3), cliffs_delta_auc=round(cliff_delta(a.AUC, b.AUC), 3),
                          mannwhitney_p=stats.mannwhitneyu(a.AUC, b.AUC, alternative="two-sided").pvalue))
cres = pd.DataFrame(crows).sort_values("cliffs_delta_auc"); cres.to_csv(f"{TAB}/gdsc_control_drugs_lung_mutant_vs_wt.csv", index=False)
P("\nControl compounds (lung lines, EGFR-mutant vs WT):"); P(cres.to_string())

fig, ax = plt.subplots(1, 2, figsize=(10, 4.3))
o = oso[(oso.OncotreeLineage == "Lung")]
m = o[o.EGFR_status.isin(["L858R", "exon19del", "other_activating_missense", "exon20ins"])].dropna(subset=["AUC"]); w = o[o.EGFR_status == "WT"].dropna(subset=["AUC"])
ax[0].scatter(np.random.default_rng(1).normal(0, 0.05, len(m)), m.AUC, label=f"EGFR-mutant lung (n={len(m)})")
ax[0].scatter(np.random.default_rng(2).normal(1, 0.05, len(w)), w.AUC, label=f"EGFR wild-type lung (n={len(w)})")
ax[0].boxplot([m.AUC, w.AUC], positions=[0, 1], widths=0.4, showfliers=False)
ax[0].set_xticks([0, 1]); ax[0].set_xticklabels(["EGFR-mutant", "EGFR wild-type"]); ax[0].set_ylabel("GDSC2 osimertinib AUC"); ax[0].legend(fontsize=8)
ax[0].set_title("Osimertinib sensitivity of lung lines")
for i, (lab, dd) in enumerate([("osimertinib", g[g.DRUG_ID == 1919]), ("erlotinib", g[g.DRUG_ID == 1168]), ("gefitinib", g[g.DRUG_ID == 1010])]):
    dd = dd[dd.OncotreeLineage == "Lung"]
    a = dd[dd.EGFR_status.isin(["L858R", "exon19del"])].dropna(subset=["AUC"]).AUC; b = dd[dd.EGFR_status == "WT"].dropna(subset=["AUC"]).AUC
    ax[1].bar([i - 0.2, i + 0.2], [a.median(), b.median()], width=0.4, color=["C3", "C0"])
    ax[1].text(i - 0.2, a.median(), f"n={len(a)}", ha="center", va="bottom", fontsize=8); ax[1].text(i + 0.2, b.median(), f"n={len(b)}", ha="center", va="bottom", fontsize=8)
ax[1].set_xticks(range(3)); ax[1].set_xticklabels(["osimertinib", "erlotinib", "gefitinib"]); ax[1].set_ylabel("median AUC (lung lines)"); ax[1].set_title("Median AUC: EGFR-mutant (red) vs WT (blue)")
plt.tight_layout(); plt.savefig(f"{FIG}/gdsc_osimertinib_lung.png", dpi=130)
open("/app/analysis/logs/gdsc_analysis.log", "w").write(log.getvalue())
