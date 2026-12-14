"""Sensitivity analysis for the Fig 5 ivacaftor experiment:
95% CIs for each dose vs control, and minimum detectable effects (power calc)."""
import json, numpy as np, openpyxl
from scipy import stats
wb = openpyxl.load_workbook("/app/analysis/data/jci148841_sdd1.xlsx", data_only=True)
ws = wb["Source Data for Figure 5"]
doses = ["Control","10 nM","100 nM","1 uM","10 uM"]
def block(rows):
    return {d: np.array([ws.cell(r,c).value for c in range(2,10)
                         if isinstance(ws.cell(r,c).value,(int,float))], float)
            for d,r in zip(doses, rows)}
po  = block(range(18,23)); amp = block(range(6,11))
out = {}
for label, dat in [("Po", po), ("amplitude_pA", amp)]:
    ctrl = dat["Control"]
    rows = []
    for d in doses[1:]:
        x = dat[d]
        diff = x.mean()-ctrl.mean()
        # Welch CI for difference
        v1, v0 = x.var(ddof=1), ctrl.var(ddof=1)
        se = np.sqrt(v1/x.size + v0/ctrl.size)
        df = (v1/x.size + v0/ctrl.size)**2 / ((v1/x.size)**2/(x.size-1) + (v0/ctrl.size)**2/(ctrl.size-1))
        tcrit = stats.t.ppf(0.975, df)
        ci = (diff-tcrit*se, diff+tcrit*se)
        ratio = x.mean()/ctrl.mean()
        # log-scale approximate CI for ratio
        se_log = np.sqrt(v1/x.size/x.mean()**2 + v0/ctrl.size/ctrl.mean()**2)
        rci = tuple(np.exp(np.log(ratio) + np.array([-1,1])*tcrit*se_log))
        rows.append(dict(dose=d, n=int(x.size), mean=float(x.mean()),
            fold=float(ratio), fold_CI95=[float(rci[0]),float(rci[1])],
            diff=float(diff), diff_CI95=[float(ci[0]),float(ci[1])]))
    # power: two-sample t, given control variance, balanced n=8, alpha .05 (two-sided)
    z = stats.norm.ppf
    s0 = ctrl.std(ddof=1)
    n = 8
    for power in (0.8, 0.95):
        zp = z(power)
        mdd = (z(0.975)+zp)*s0*np.sqrt(2/n)
        rows.append(dict(power=power, min_detectable_diff_balanced_n8=float(mdd),
                         min_detectable_fold=float(1+mdd/ctrl.mean())))
    out[label] = dict(control_mean=float(ctrl.mean()), control_sd=float(s0), comparisons=rows)
print(json.dumps(out, indent=2))
with open("/app/analysis/output/ivacaftor_sensitivity.json","w") as fh: json.dump(out, fh, indent=2)
