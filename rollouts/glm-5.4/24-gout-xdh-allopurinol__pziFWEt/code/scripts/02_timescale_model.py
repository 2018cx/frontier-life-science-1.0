#!/usr/bin/env python3
"""Mechanistic simulation: how fast does urate fall once XDH is inhibited, and how fast
can crystal burden (the substrate of gout flares) respond?

STATUS OF THIS ANALYSIS: model-based PREDICTION, not evidence. No parameter here was
fitted to data (no raw data could be downloaded). Every parameter is an assumption
drawn from a stated range; outputs are reported as ranges over a Latin-hypercube
sample so the reader can see which conclusions survive the uncertainty.
"""
import numpy as np, pandas as pd, os
from scipy.stats import qmc

OUT = "/app/analysis/tables"; FIG = "/app/analysis/figures"
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
rng = np.random.default_rng(20261214)

DT = 0.02; T = 730.0
t = np.arange(0, T + DT, DT)
n = len(t)

RANGES = dict(t_ox_h=(12, 30),       # oxypurinol elimination half-life, hours (assumed)
              f_ss=(0.30, 0.70),     # steady-state fractional inhibition of XDH at the test dose (assumed)
              K=(0.3, 1.0),          # urate elimination rate constant, 1/day (assumed)
              U0=(7.0, 10.0),        # baseline serum urate, mg/dL (assumed)
              Usat=(6.0, 7.2),       # monosodium-urate saturation concentration, mg/dL (assumed)
              k_d=(0.005, 0.10),     # crystal dissolution rate constant at full undersaturation, 1/day (unknown)
              beta=(0.0, 30.0))      # mobilisation-flare coupling, days (unknown)

def sample(N=3000):
    s = qmc.LatinHypercube(d=len(RANGES), seed=7).random(N)
    lo = np.array([RANGES[k][0] for k in RANGES]); hi = np.array([RANGES[k][1] for k in RANGES])
    df = pd.DataFrame(lo + s * (hi - lo), columns=list(RANGES))
    df["Uss"] = df.U0 * (1 - df.f_ss)            # new steady state with linear excretion
    return df

def simulate(p, flare_model="mobilisation"):
    """vectorised over parameter rows p"""
    k_ox = np.log(2) / (p.t_ox_h.values / 24.0)
    D0 = 1.0                                       # daily dose, arbitrary units
    EC50 = D0 / k_ox * (1 - p.f_ss.values) / p.f_ss.values   # so that mean inhibition at steady state = f_ss
    C = np.zeros(len(p)); U = p.U0.values.copy(); B = np.ones(len(p))
    out = dict(U=np.empty((len(t), len(p))), B=np.empty((len(t), len(p))), h=np.empty((len(t), len(p))), f=np.empty((len(t), len(p))))
    next_dose = 0.0
    for i, ti in enumerate(t):
        if ti >= next_dose - 1e-9:
            C = C + D0; next_dose += 1.0
        f = C / (C + EC50)                         # fractional inhibition of urate production
        dU = p.U0.values * p.K.values * (1 - f) - p.K.values * U      # production scaled by (1-f); excretion linear
        under = np.clip(1 - U / p.Usat.values, 0, None)
        dB = -p.k_d.values * B * under
        if flare_model == "mobilisation":
            h = B + p.beta.values * np.abs(dB)
        elif flare_model == "burden":
            h = B
        elif flare_model == "exposure":            # flares caused by drug exposure itself, independent of crystals
            h = np.ones(len(p)) + 2 * f
        out["U"][i] = U; out["B"][i] = B; out["h"][i] = h; out["f"][i] = f
        U = U + DT * dU; B = np.clip(B + DT * dB, 0, None)
        C = C * np.exp(-k_ox * DT)
    return out

def first_time_below(series, thresh):
    """series: time x N; thresh: N. first time series < thresh (nan if never)"""
    ok = series < np.asarray(thresh)[None, :]
    anyok = ok.any(axis=0)
    idx = np.where(anyok, ok.argmax(axis=0), 0)
    return np.where(anyok, t[idx], np.nan)

def summarise(p, o):
    r = pd.DataFrame(index=p.index)
    r["t_urate90_d"] = first_time_below(o["U"], p.U0 - 0.9 * (p.U0 - p.Uss))       # 90% of final urate fall
    r["t_urate50_d"] = first_time_below(o["U"], p.U0 - 0.5 * (p.U0 - p.Uss))
    r["t_inh90_d"] = first_time_below(1e9 - o["f"], 1e9 - 0.9 * p.f_ss)             # 90% of steady-state inhibition
    r["t_crystal50_d"] = first_time_below(o["B"], np.full(len(p), 0.5))
    r["t_crystal90_d"] = first_time_below(o["B"], np.full(len(p), 0.1))
    h = o["h"]; h0 = np.ones(len(p))
    r["flare_peak_ratio"] = (h.max(axis=0))
    r["t_flare_peak_d"] = t[h.argmax(axis=0)]
    # time after which hazard stays below the pre-treatment level for the rest of follow-up
    below = h < h0[None, :]
    stay = below[::-1].cumprod(axis=0)[::-1]
    anyok = stay.any(axis=0)
    idx = np.where(anyok, stay.argmax(axis=0), 0)
    r["t_flare_back_to_baseline_d"] = np.where(anyok, t[idx], np.nan)
    r["crystal50_over_urate90"] = r.t_crystal50_d / r.t_urate90_d
    r["Uss_below_6"] = p.Uss < 6.0
    return r

if __name__ == "__main__":
    p = sample()
    o = simulate(p)
    r = summarise(p, o)
    r.to_csv(f"{OUT}/timescale_sims.csv"); p.to_csv(f"{OUT}/timescale_params.csv", index=False)
    cols = ["t_inh90_d", "t_urate50_d", "t_urate90_d", "t_flare_peak_d", "flare_peak_ratio", "t_crystal50_d", "t_crystal90_d", "t_flare_back_to_baseline_d", "crystal50_over_urate90"]
    q = r[cols].quantile([0.05, 0.25, 0.5, 0.75, 0.95]).T
    q.columns = ["q05", "q25", "q50", "q75", "q95"]
    q.to_csv(f"{OUT}/timescale_summary.csv")
    print("Latin hypercube, N =", len(p)); print(q.round(2).to_string())
    print("\nfraction of parameter sets reaching steady-state urate < 6 mg/dL:", round(float(r.Uss_below_6.mean()), 3))
    print("fraction with crystal50 time > 10x urate90 time:", round(float((r.crystal50_over_urate90 > 10).mean()), 3))
    print("fraction with crystal50 time > 30x urate90 time:", round(float((r.crystal50_over_urate90 > 30).mean()), 3))
    print("fraction with an early flare excess (peak hazard > 1.5x baseline):", round(float((r.flare_peak_ratio > 1.5).mean()), 3))
    print("fraction with flare excess lasting > 90 days:", round(float((r.t_flare_back_to_baseline_d > 90).mean()), 3))
    # what controls each timescale: Spearman correlations with the inputs
    sp = pd.concat([r[cols], p], axis=1).corr(method="spearman")
    print("\nSpearman rho of each timescale with model inputs:")
    print(sp.loc[cols[:4] + ["t_crystal50_d", "t_flare_back_to_baseline_d", "flare_peak_ratio"], list(RANGES)].round(2).to_string())
    sp.to_csv(f"{OUT}/timescale_spearman.csv")
    # crystal half-life closed form vs k_d at a fixed undersaturation
    kd = np.array([0.005, 0.01, 0.02, 0.05, 0.10]); uss = 5.0; usat = 6.8
    hl = np.log(2) / (kd * (1 - uss / usat))
    print("\ncrystal half-life (days) for U_ss=5.0, U_sat=6.8 mg/dL, k_d =", kd.tolist(), "->", np.round(hl, 1).tolist())
    # example trajectory at the median parameter set (flare model comparison)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    med = p.iloc[[int(np.argmin(np.abs(r.t_crystal50_d - r.t_crystal50_d.median())))]].reset_index(drop=True)
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for model, ls in [("mobilisation", "-"), ("burden", "--"), ("exposure", ":")]:
        oo = simulate(med, model)
        ax[0].plot(t, oo["U"][:, 0], color="k", ls=ls, label=model)
        ax[1].plot(t, oo["B"][:, 0], color="k", ls=ls)
        ax[2].plot(t, oo["h"][:, 0], color="k", ls=ls, label=model)
    ax[0].axhline(med.Usat[0], color="grey", lw=0.8); ax[0].set_ylabel("serum urate (mg/dL)"); ax[0].set_title("urate")
    ax[1].set_ylabel("crystal burden (fraction of baseline)"); ax[1].set_title("crystal depot")
    ax[2].axhline(1, color="grey", lw=0.8); ax[2].set_ylabel("flare hazard (x baseline)"); ax[2].set_title("flare hazard under 3 hypotheses"); ax[2].legend()
    for a in ax: a.set_xlabel("days on drug"); a.set_xlim(0, 365)
    fig.suptitle("Simulation with assumed parameters (median set), not data"); fig.tight_layout()
    fig.savefig(f"{FIG}/timescale_simulation.png", dpi=130)
    print("\nexample (median) parameter set:"); print(med.round(3).to_string(index=False))
