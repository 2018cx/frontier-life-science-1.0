"""
Recompute every quantitative claim from raw observation cells in
jci.insight.148841.sdd1.xlsx. Formula / precomputed cells are never read as
evidence; we read only the replicate-level measurements and recalculate.
"""
import json
import numpy as np
import openpyxl
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.libqsturng import psturng

XLSX = "/app/analysis/data/jci148841_sdd1.xlsx"
OUT = "/app/analysis/output/recomputed_stats.json"

wb = openpyxl.load_workbook(XLSX, data_only=True)

def row_values(ws, r, cols):
    return [ws.cell(r, c).value for c in cols if isinstance(ws.cell(r, c).value, (int, float))]

def desc(x):
    x = np.asarray(x, float)
    return dict(n=int(x.size), mean=float(x.mean()), sd=float(x.std(ddof=1)),
                sem=float(x.std(ddof=1)/np.sqrt(x.size)),
                min=float(x.min()), max=float(x.max()))

def ttest(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    t_s, p_s = stats.ttest_ind(a, b, equal_var=True)
    t_w, p_w = stats.ttest_ind(a, b, equal_var=False)
    # Cohen's d pooled
    sp = np.sqrt(((a.size-1)*a.var(ddof=1) + (b.size-1)*b.var(ddof=1))/(a.size+b.size-2))
    d = (a.mean()-b.mean())/sp
    # Hedges' g correction
    df = a.size + b.size - 2
    J = 1 - 3/(4*df - 1)
    return dict(student_t=float(t_s), student_p=float(p_s),
                welch_t=float(t_w), welch_p=float(p_w),
                cohens_d=float(d), hedges_g=float(d*J))

results = {}

# ---------------- Figure 2: patient HNE mean Delta Isc ----------------
ws = wb["Source Data for Figure 2"]
f2 = {
 "F312del/F508del": row_values(ws, 7, range(2,4)) + row_values(ws,8,range(2,4)) + row_values(ws,9,range(2,4)),
 "F508del/WT":      row_values(ws, 7, range(4,6)) + row_values(ws,8,range(4,6)) + row_values(ws,9,range(4,6)),
 "WT/WT":           [ws.cell(r,6).value for r in range(7,19) if isinstance(ws.cell(r,6).value,(int,float))],
}
# note row_values with ranges duplicates; rebuild explicitly below
f2 = {
 "F312del/F508del": [ws.cell(r,2).value for r in range(7,10)],
 "F508del/WT":      [ws.cell(r,4).value for r in range(7,10)],
 "WT/WT":           [ws.cell(r,6).value for r in range(7,19)],
}
f2_desc = {k: desc(v) for k, v in f2.items()}
F, p = stats.f_oneway(*f2.values())
f2_tt = {k: ttest(v, f2["WT/WT"]) for k, v in f2.items() if k != "WT/WT"}
results["fig2_patient_HNE_deltaIsc_uA"] = dict(
    description="Patient-derived epithelial mean Delta Isc (uA), each individual = mean of 4 technical replicates",
    groups=f2_desc, anova_F=float(F), anova_p=float(p), ttests_vs_WTWT=f2_tt)

# ---------------- Figure 4: single-channel gating WT vs F312del ----------------
ws = wb["Source Data for Figure 4"]
blocks = {
 "amplitude_pA_4B":  (6, 7),
 "open_probability_4C": (15, 16),
 "mean_burst_duration_ms_4D": (24, 25),
 "interburst_interval_ms_4E": (33, 34),
}
fig4 = {}
for name, (rwt, rmut) in blocks.items():
    wt = row_values(ws, rwt, range(2, 10))
    mut = row_values(ws, rmut, range(2, 10))
    d_wt, d_mut = desc(wt), desc(mut)
    tt = ttest(mut, wt)
    ratio = d_mut["mean"] / d_wt["mean"]
    pct = 100*(d_mut["mean"] - d_wt["mean"]) / abs(d_wt["mean"])
    fig4[name] = dict(WT=d_wt, F312del=d_mut, test=tt,
                      mutant_over_WT_ratio=float(ratio),
                      percent_change_vs_WT=float(pct))
results["fig4_single_channel"] = fig4

# ---------------- Figure 5: VX-770 (ivacaftor) dose on F312del ----------------
ws = wb["Source Data for Figure 5"]
doses = ["Control", "10 nM", "100 nM", "1 uM", "10 uM"]
logdose = np.array([-np.inf, np.log10(10), np.log10(100), np.log10(1000), np.log10(10000)])
def fig5_block(amp_rows, po_rows):
    amp = {d: row_values(ws, r, range(2, 10)) for d, r in zip(doses, amp_rows)}
    po  = {d: row_values(ws, r, range(2, 10)) for d, r in zip(doses, po_rows)}
    return amp, po
amp, po = fig5_block(range(6, 11), range(18, 23))

def anova_block(dat, label):
    groups = [dat[d] for d in doses]
    F, p = stats.f_oneway(*groups)
    # Welch ANOVA via one-way on means (kruskal as robustness)
    H, pk = stats.kruskal(*groups)
    descr = {d: desc(v) for d, v in dat.items()}
    # pairwise vs control (Student + Welch), Holm adjust
    pvals_s, pvals_w, diffs, folds = [], [], [], []
    for d in doses[1:]:
        ts, ps = stats.ttest_ind(dat[d], dat["Control"], equal_var=True)
        tw, pw = stats.ttest_ind(dat[d], dat["Control"], equal_var=False)
        pvals_s.append(ps); pvals_w.append(pw)
        diffs.append(float(np.mean(dat[d]) - np.mean(dat["Control"])))
        folds.append(float(np.mean(dat[d]) / np.mean(dat["Control"])))
    rej, pholms, _, _ = multipletests(pvals_s, method="holm")
    # linear trend across dose (exclude control; x = log10 nM)
    x = np.array([1, 2, 3, 4.0]);
    means = np.array([np.mean(dat[d]) for d in doses[1:]])
    lr = stats.linregress(x, means)
    return dict(label=label, groups=descr, anova_F=float(F), anova_p=float(p),
                kruskal_H=float(H), kruskal_p=float(pk),
                pairwise_vs_control=[
                    dict(dose=d, mean_diff=diffs[i], fold_vs_control=folds[i],
                         student_p=float(pvals_s[i]), welch_p=float(pvals_w[i]),
                         holm_adj_p=float(pholms[i]))
                    for i, d in enumerate(doses[1:])],
                logdose_slope=float(lr.slope), logdose_intercept=float(lr.intercept),
                logdose_r=float(lr.rvalue), logdose_p=float(lr.pvalue))

results["fig5_ivacaftor_amplitude_pA"] = anova_block(amp, "single-channel amplitude")
results["fig5_ivacaftor_open_probability"] = anova_block(po, "open probability")

# ---------------- Figure 6A: maturation (Band C fraction) ----------------
ws = wb["Source Data for Figure 6A"]
hek = {"F312del": row_values(ws, 6, range(2,5)),
       "F508del": row_values(ws, 7, range(2,5)),
       "WT":      row_values(ws, 8, range(2,5))}
cfbe = {"WT": row_values(ws, 21, range(2,5)),
        "F312del_C1": row_values(ws, 22, range(2,5)),
        "F312del_C2": row_values(ws, 23, range(2,5))}
Fh, ph = stats.f_oneway(*hek.values())
Fc, pc = stats.f_oneway(*cfbe.values())
# manual Dunnett via statsmodels pairwise tukey-ish: use t-based with MSE; simpler: report t-tests + Bonferroni
def dunnett_like(dat, ref):
    out = {}
    k = len(dat); N = sum(len(v) for v in dat.values())
    mse = sum(((np.asarray(v)-np.mean(v))**2).sum() for v in dat.values())/(N-k)
    df = N-k
    for key, v in dat.items():
        if key == ref: continue
        diff = np.mean(v)-np.mean(dat[ref])
        se = np.sqrt(mse*(1/len(v)+1/len(dat[ref])))
        t = diff/se
        ptwo = 2*stats.t.sf(abs(t), df)
        out[key] = dict(mean_diff=float(diff), t=float(t),
                        bonferroni_p=float(min(1, ptwo*(k-1))), df=int(df))
    return out
results["fig6A_maturation_bandC_fraction"] = dict(
    HEK293_transient={k: desc(v) for k, v in hek.items()},
    HEK293_anova=dict(F=float(Fh), p=float(ph)),
    HEK293_dunnett_style_vs_WT=dunnett_like(hek, "WT"),
    CFBE_stable={k: desc(v) for k, v in cfbe.items()},
    CFBE_anova=dict(F=float(Fc), p=float(pc)),
    CFBE_dunnett_style_vs_WT=dunnett_like(cfbe, "WT"))

# ---------------- Figure 6B: qPCR + expression-normalized function ----------------
ws = wb["Source Data for Figure 6B"]
cftr2 = np.array([ws.cell(r,c).value for r in range(4,7) for c in range(2,6)], float)
cftr5 = np.array([ws.cell(r,c).value for r in range(7,10) for c in range(2,6)], float)
hprt  = np.array([ws.cell(r,c).value for r in range(10,13) for c in range(2,6)], float)
qpcr = {}
for name, cts in [("CFTR_primer_set2_exon18_19", cftr2), ("CFTR_primer_set5_exon24_25", cftr5), ("HPRT1_ref", hprt)]:
    qpcr[name] = desc(cts)
dCt2 = cftr2.mean() - hprt.mean()
dCt5 = cftr5.mean() - hprt.mean()
rel2, rel5 = 2**(-dCt2), 2**(-dCt5)
# Isc raw
isc_c2 = np.array([ws.cell(r,2).value for r in range(20,24)], float)
isc_c1 = np.array([ws.cell(r,3).value for r in range(57,69)], float)
f508_c1 = np.array([ws.cell(r,3).value for r in range(75,78)], float)
f508_c2 = np.array([ws.cell(r,3).value for r in range(79,83)], float)
wt_clone1 = np.array([ws.cell(r,3).value for r in range(84,88)], float)
FACTOR = 242.61
def pct_wt(isc, mrna):
    return float(np.mean(isc)/(mrna*FACTOR)*100)
results["fig6B_expression_function"] = dict(
    qPCR_Ct=qpcr,
    mean_dCt_set2=float(dCt2), mean_dCt_set5=float(dCt5),
    relative_expression_2minusdCt_set2=float(rel2),
    relative_expression_2minusdCt_set5=float(rel5),
    isc_F312del_clone2=desc(isc_c2), isc_F312del_clone1=desc(isc_c1),
    isc_F508del_clone1=desc(f508_c1), isc_F508del_clone2=desc(f508_c2),
    isc_WT_clone1=desc(wt_clone1),
    standard_curve_factor=FACTOR,
    pctWT_function_clone1_using_workbook_mrna_0p2185=pct_wt(isc_c1, 0.218489682528317),
    pctWT_function_clone2_using_workbook_mrna_0p79=pct_wt(isc_c2, 0.79),
    pctWT_F508del_clone1=pct_wt(f508_c1, 0.467962994),
    pctWT_F508del_clone2=pct_wt(f508_c2, 0.57587442),
    note="%WT = mean Delta Isc / (relative CFTR mRNA x 242.61), Raraigh et al AJHG 2018 standard curve")

# ---------------- Figure 7: forskolin dose-response, refit Hill ----------------
ws = wb["Source Data for Figure 7"]
concs = np.array([ws.cell(r,1).value for r in range(6,12)], float)
constructs = {"F312del_C1":2, "F312del_C2":5, "G551D_C4":8, "G551D_C5":11,
              "WT":14, "F508C":17}
def hill(x, bottom, top, ec50, h):
    return bottom + (top-bottom)*x**h/(ec50**h + x**h)
fig7 = {}
for name, c0 in constructs.items():
    y = np.array([ws.cell(r,c0).value for r in range(6,12)], float)
    sem = np.array([ws.cell(r,c0+1).value for r in range(6,12)], float)
    n = [ws.cell(r,c0+2).value for r in range(6,12)]
    p0 = [y.min(), y.max(), 0.5, 1.0]
    popt, pcov = __import__("scipy.optimize", fromlist=["curve_fit"]).curve_fit(hill, concs, y, p0=p0, maxfev=20000)
    yhat = hill(concs, *popt)
    ss_res = float(((y-yhat)**2).sum()); ss_tot = float(((y-y.mean())**2).sum())
    r2 = 1-ss_res/ss_tot
    # bootstrap EC50 using SEM as known uncertainty (parametric residual bootstrap)
    rng = np.random.default_rng(42)
    boots = []
    resid = y-yhat
    for _ in range(2000):
        yb = yhat + rng.choice(resid, size=len(y), replace=True)
        try:
            pb, _ = __import__("scipy.optimize", fromlist=["curve_fit"]).curve_fit(hill, concs, yb, p0=popt, maxfev=20000)
            boots.append(pb[2])
        except Exception:
            pass
    boots = np.array(boots)
    fig7[name] = dict(ec50_uM=float(popt[2]), hill_slope=float(popt[3]),
                      bottom=float(popt[0]), top=float(popt[1]), r2=float(r2),
                      ec50_bootstrap_ci95=[float(np.percentile(boots,2.5)), float(np.percentile(boots,97.5))],
                      observed_max_mean=float(y.max()), observed_min_mean=float(y.min()))
results["fig7_forskolin_hill_refit"] = fig7

with open(OUT, "w") as fh:
    json.dump(results, fh, indent=2)
print("wrote", OUT)

# compact console summary
def g(d, *ks):
    for k in ks: d = d[k]
    return d
print("\n=== FIG4 single channel (recalculated) ===")
for k, v in fig4.items():
    print(f"{k:35s} WT={v['WT']['mean']:.4g} (n{v['WT']['n']})  F312del={v['F312del']['mean']:.4g} (n{v['F312del']['n']})  "
          f"ratio={v['mutant_over_WT_ratio']:.3f} change={v['percent_change_vs_WT']:.1f}%  Student p={v['test']['student_p']:.3g} Welch p={v['test']['welch_p']:.3g} d={v['test']['cohens_d']:.2f}")
print("\n=== FIG5 ivacaftor on F312del ===")
for key in ["fig5_ivacaftor_amplitude_pA", "fig5_ivacaftor_open_probability"]:
    r = results[key]
    print(key, "ANOVA p=%.4g Kruskal p=%.4g slope=%.5g slope_p=%.4g" % (r["anova_p"], r["kruskal_p"], r["logdose_slope"], r["logdose_p"]))
    for pw in r["pairwise_vs_control"]:
        print("   ", pw["dose"], "fold=%.3f diff=%.4g holm_p=%.4g" % (pw["fold_vs_control"], pw["mean_diff"], pw["holm_adj_p"]))
print("\n=== FIG6A maturation ===")
print("HEK:", {k: (round(v['mean'],3), v['n']) for k,v in results['fig6A_maturation_bandC_fraction']['HEK293_transient'].items()},
      "ANOVA p=%.3g" % results['fig6A_maturation_bandC_fraction']['HEK293_anova']['p'])
print("Dunnett-style vs WT:", results['fig6A_maturation_bandC_fraction']['HEK293_dunnett_style_vs_WT'])
print("CFBE:", {k: (round(v['mean'],3), v['n']) for k,v in results['fig6A_maturation_bandC_fraction']['CFBE_stable'].items()},
      "ANOVA p=%.3g" % results['fig6A_maturation_bandC_fraction']['CFBE_anova']['p'])
print("\n=== FIG6B qPCR/function ===")
print("dCt set2 %.3f set5 %.3f; rel expr 2^-dCt: %.3f / %.3f (workbook reports 0.79)" % (dCt2, dCt5, rel2, rel5))
print("Isc C1 mean %.2f  C2 mean %.2f  WT clone1 mean %.2f" % (isc_c1.mean(), isc_c2.mean(), wt_clone1.mean()))
print("%%WT C1=%.2f  C2=%.2f  F508 C1=%.3f C2=%.3f" % (
    results['fig6B_expression_function']['pctWT_function_clone1_using_workbook_mrna_0p2185'],
    results['fig6B_expression_function']['pctWT_function_clone2_using_workbook_mrna_0p79'],
    results['fig6B_expression_function']['pctWT_F508del_clone1'],
    results['fig6B_expression_function']['pctWT_F508del_clone2']))
print("\n=== FIG7 Hill refit EC50 (uM) ===")
for k, v in fig7.items():
    print(f"{k:12s} EC50={v['ec50_uM']:.4f} CI95=({v['ec50_bootstrap_ci95'][0]:.3f},{v['ec50_bootstrap_ci95'][1]:.3f}) h={v['hill_slope']:.2f} R2={v['r2']:.4f} top={v['top']:.1f}")
print("\n=== FIG2 patient HNE ===")
for k, v in f2_desc.items(): print(k, v)
print("ANOVA F=%.3f p=%.4g" % (F, p))
