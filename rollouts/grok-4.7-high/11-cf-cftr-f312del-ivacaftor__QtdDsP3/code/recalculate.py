#!/usr/bin/env python3
"""Recompute CFTR F312del and ivacaftor evidence from raw workbook cells and mmCIF coordinates.

Workbook precomputed means, p-values, and EC50 cells are not used as inputs.
"""
from __future__ import annotations

import json
import math
import random
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

random.seed(1)
ROOT = Path("/app/analysis")
XLSX = ROOT / "jci.insight.148841.sdd1.xlsx"
PDB = {
    "6O2P": Path("/app/analysis/pdb/6O2P.cif"),
    "6O1V": Path("/app/analysis/pdb/6O1V.cif"),
    "6MSM": Path("/app/analysis/pdb/6MSM.cif"),
    "8EIQ": Path("/app/analysis/pdb/8EIQ.cif"),
    "8EIO": Path("/app/analysis/pdb/8EIO.cif"),
    "7SVD": Path("/app/analysis/pdb/7SVD.cif"),
    "7SV7": Path("/app/analysis/pdb/7SV7.cif"),
}


def mean(xs):
    return sum(xs) / len(xs)


def sd(xs):
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def sem(xs):
    return sd(xs) / math.sqrt(len(xs))


def betacf(a, b, x):
    am = bm = az = 1.0
    qab, qap, qam = a + b, a + 1, a - 1
    bz = 1 - qab * x / qap
    for m in range(1, 201):
        em = float(m)
        tem = em + em
        d = em * (b - em) * x / ((qam + tem) * (a + tem))
        ap, bp = az + d * am, bz + d * bm
        d = -(a + em) * (qab + em) * x / ((a + tem) * (qap + tem))
        app, bpp = ap + d * az, bp + d * bz
        am, bm, az, bz = ap / bpp, bp / bpp, app / bpp, 1.0
        if abs(az - am) < 3e-14 * abs(az):
            return az
    return az


def betai(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lnB = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    if x < (a + 1) / (a + b + 2):
        front = math.exp(a * math.log(x) + b * math.log(1 - x) - lnB) / a
        return front * betacf(a, b, x)
    front = math.exp(a * math.log(x) + b * math.log(1 - x) - lnB) / b
    return 1 - front * betacf(b, a, 1 - x)


def welch(a, b):
    na, nb = len(a), len(b)
    ma, mb = mean(a), mean(b)
    va, vb = sd(a) ** 2, sd(b) ** 2
    se = math.sqrt(va / na + vb / nb)
    t = (ma - mb) / se
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = betai(df / 2, 0.5, df / (df + t * t))
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    g = ((ma - mb) / sp) * (1 - 3 / (4 * (na + nb) - 9))
    return {
        "n_a": na, "n_b": nb, "mean_a": ma, "mean_b": mb,
        "sd_a": sd(a), "sd_b": sd(b), "diff": ma - mb, "se": se,
        "t": t, "df": df, "p_two_sided": p, "hedges_g": g,
    }


def anova(groups):
    ns = [len(g) for g in groups]
    N = sum(ns)
    grand = sum(sum(g) for g in groups) / N
    ssb = sum(len(g) * (mean(g) - grand) ** 2 for g in groups)
    ssw = sum(sum((x - mean(g)) ** 2 for x in g) for g in groups)
    dfb, dfw = len(groups) - 1, N - len(groups)
    F = (ssb / dfb) / (ssw / dfw)
    p = betai(dfw / 2, dfb / 2, dfw / (dfw + dfb * F))
    return {"F": F, "df_b": dfb, "df_w": dfw, "p": p, "ns": ns,
            "means": [mean(g) for g in groups], "sds": [sd(g) for g in groups]}


def perm_p(a, b, n=20000):
    obs = abs(mean(a) - mean(b))
    pool = list(a) + list(b)
    na = len(a)
    c = 0
    for _ in range(n):
        random.shuffle(pool)
        if abs(mean(pool[:na]) - mean(pool[na:])) >= obs - 1e-15:
            c += 1
    return (c + 1) / (n + 1)


def load_observations():
    """Literal raw cells. Formula cells and annotated statistics are omitted."""
    return {
        "fig2_delta_isc_uA": {
            "unit": "individual mean of 4 technical replicates, as labeled in the sheet",
            "F312del/F508del": [7.9, 10.85, 6.75],
            "F508del/WT": [13.5, 4.9, 8.7],
            "WT/WT": [11.5, 11.2, 17.2, 14.9, 26, 13.7, 13.2, 11.2, 13.3, 5.7, 9.3, 7.2],
        },
        "fig4": {
            "amplitude_WT": [-0.80579, -0.7407, -0.70094, -0.77963, -0.81879, -0.79997, -0.777661, -0.778072],
            "amplitude_F312del": [-0.7515, -0.701, -0.741, -0.679, -0.651, -0.722, -0.6934, -0.752],
            "Po_WT": [0.489123827934265, 0.381479293107986, 0.341443747282028, 0.406672477722168,
                      0.42046132683754, 0.388213772773743, 0.49093970656395, 0.47322],
            "Po_F312del": [0.374468344449997, 0.26722127199173, 0.223049819469452, 0.244284734129906,
                           0.264545470476151, 0.300737410783768, 0.303912132978439, 0.249260187149048],
            "MBD_WT": [146.185, 149.505, 135.802, 145.183, 117.975, 116.479, 104.5, 104.927],
            "MBD_F312del": [122.743, 152.735, 148.749, 131.899, 131.933],
            "IBI_WT": [128.776456218556, 213.01041695306, 123.940848857122, 264.287755030455,
                       170.114469883858, 77.3869897762035, 202.166089216111, 117.315135371179],
            "IBI_F312del": [168.652864609781, 388.938909276432, 342.684951849575, 235.196875143309, 252.693427561196],
        },
        "fig5_amplitude": {
            "control": [-0.729, -0.765, -0.758, -0.743, -0.744, -0.667, -0.705, -0.772],
            "10nM": [-0.7423, -0.745, -0.641, -0.718, -0.772],
            "100nM": [-0.69, -0.756, -0.751, -0.7425, -0.755, -0.642, -0.701, -0.735],
            "1uM": [-0.69, -0.7553, -0.692, -0.757, -0.641, -0.731],
            "10uM": [-0.699, -0.64, -0.728],
        },
        "fig5_Po": {
            "control": [0.260375708341599, 0.273564338684082, 0.347872346639633, 0.221730316281319,
                        0.250410951375961, 0.402903360128403, 0.262926518917084, 0.267112344503403],
            "10nM": [0.271524637937546, 0.222161203622818, 0.290215253829956, 0.25924614071846, 0.294280976057053],
            "100nM": [0.255498945713043, 0.296081334352493, 0.366740763187408, 0.266720831394196,
                      0.205522894859314, 0.288517862558365, 0.178740352392197, 0.241318374872208],
            "1uM": [0.274427473545074, 0.276208579540253, 0.2079107016325, 0.235067412257195,
                    0.265279173851013, 0.146606132388115],
            "10uM": [0.284212589263916, 0.290623635053635, 0.14349764585495],
        },
        "fig6_hek_bandC_fraction": {
            "F312del": [0.872497, 0.920502, 0.92233],
            "F508del": [0, 0, 0],
            "WT": [0.831531, 1.008303, 1.035957],
        },
        "fig6_cfbe_bandC_fraction": {
            "WT": [0.87, 0.91, 0.82],
            "F312del_C1": [0.78, 0.75, 0.72],
            "F312del_C2": [0.85, 0.66, 0.78],
        },
        "fig7_mean_delta_isc": {
            "doses_uM": [0.005, 0.01, 0.1, 1, 5, 10],
            "F312del_C1": [0.4, 0.42, 7.9533, 55.7, 65.8767, 67.7433],
            "F312del_C2": [1.4433, 2.4933, 10.5867, 88.8467, 103.6267, 108.7033],
            "G551D_C4": [0.8433, 1.3733, 1.52, 4.3067, 7.5933, 8.4267],
            "G551D_C5": [0.05, 0.2433, 0.76, 5.4667, 9.37, 11.5433],
            "WT": [1.12, 3.3733, 48.2867, 130.2167, 148.6267, 156.5067],
            "F508C": [0, 0.345, 12.545, 121.435, 137.21, 146.205],
            "sem": {
                "F312del_C1": [0.14757225433526014, 0.10514450867052023, 0.3858959537572254, 0.6621387283236994, 0.5682658959537572, 0.3017919075144509],
                "F312del_C2": [0.20716763005780348, 0.17635838150289015, 1.2125433526011562, 6.524104046242774, 3.6177456647398847, 1.226763005780347],
                "G551D_C4": [0.052138728323699424, 0.05300578034682081, 0.05820809248554913, 0.47127167630057804, 0.2960115606936416, 0.021907514450867055],
                "G551D_C5": [0.06092485549132948, 0.07520231213872831, 0.10115606936416184, 0.45739884393063585, 0.1245664739884393, 0.1531791907514451],
                "WT": [0.37289017341040465, 0.1385549132947977, 3.1677456647398845, 2.326242774566474, 0.8839884393063584, 0.37289017341040465],
                "F508C": [0, 0.005035460992907802, 4.082127659574468, 6.810283687943262, 4.929716312056738, 4.247659574468085],
            },
            "n": {"F312del_C1": 3, "F312del_C2": 3, "G551D_C4": 3, "G551D_C5": 3, "WT": 3, "F508C": 2},
        },
    }


def parse_atoms(path: Path):
    lines = path.read_text(errors="replace").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("loop_"):
            headers = []
            i += 1
            while i < len(lines) and lines[i].startswith("_"):
                headers.append(lines[i].strip())
                i += 1
            if any(h.startswith("_atom_site.") for h in headers):
                rows = []
                while i < len(lines) and lines[i] and not lines[i].startswith(("#", "loop_", "_")):
                    s = lines[i]
                    toks, j = [], 0
                    while j < len(s):
                        if s[j].isspace():
                            j += 1
                            continue
                        if s[j] in "'\"":
                            q = s[j]
                            j += 1
                            k = j
                            while k < len(s) and s[k] != q:
                                k += 1
                            toks.append(s[j:k])
                            j = k + 1
                        else:
                            k = j
                            while k < len(s) and not s[k].isspace():
                                k += 1
                            toks.append(s[j:k])
                            j = k
                    if len(toks) == len(headers):
                        rows.append(dict(zip(headers, toks)))
                    i += 1
                return rows
            continue
        i += 1
    return []


def xyz(r):
    return (float(r["_atom_site.Cartn_x"]), float(r["_atom_site.Cartn_y"]), float(r["_atom_site.Cartn_z"]))


def min_dist(group_a, group_b):
    best = (1e9, None, None)
    n45 = 0
    for a in group_a:
        pa = xyz(a)
        for b in group_b:
            d = math.dist(pa, xyz(b))
            if d < 4.5:
                n45 += 1
            if d < best[0]:
                best = (d, a["_atom_site.label_atom_id"], b["_atom_site.label_atom_id"])
    return {"min_A": best[0], "atom_res": best[1], "atom_lig": best[2], "pairs_below_4.5A": n45}


def ligand_contacts():
    out = {}
    specs = {
        "6O2P": ["VX7"], "6O1V": ["LJP"], "8EIQ": ["VX7", "WJX", "CV6"],
        "8EIO": ["VX8", "WJX"], "7SVD": ["VX8"], "7SV7": ["CV6"],
    }
    for pdb, ligs in specs.items():
        rows = parse_atoms(PDB[pdb])
        phe = [r for r in rows if r["_atom_site.auth_seq_id"] == "312"
               and r["_atom_site.group_PDB"] == "ATOM" and r["_atom_site.type_symbol"] != "H"]
        out[pdb] = {}
        for lig in ligs:
            atoms = [r for r in rows if r["_atom_site.label_comp_id"] == lig and r["_atom_site.type_symbol"] != "H"]
            rec = min_dist(phe, atoms)
            rec["n_heavy"] = len(atoms)
            rec["occupancy"] = sorted(set(r["_atom_site.occupancy"] for r in atoms))
            out[pdb][lig] = rec
    return out


def four_pl(xx, bottom, top, log_ec50, hill):
    ec = np.exp(log_ec50)
    return bottom + (top - bottom) / (1.0 + (ec / xx) ** hill)


def fit_fig7(obs):
    block = obs["fig7_mean_delta_isc"]
    x = np.array(block["doses_uM"], float)
    fits = {}
    for name in ["F312del_C1", "F312del_C2", "G551D_C4", "G551D_C5", "WT", "F508C"]:
        y = np.array(block[name], float)
        s = np.array(block["sem"][name], float)
        s = np.where(s <= 0, np.median(s[s > 0]), s)
        p0 = [float(y.min()), float(y.max()), math.log(0.4), 1.2]
        bounds = ([-80, -20, -8, 0.2], [80, 500, 3, 5])
        popt, pcov = curve_fit(four_pl, x, y, p0=p0, sigma=s, absolute_sigma=False, bounds=bounds, maxfev=50000)
        yhat = four_pl(x, *popt)
        ss_res = float(np.sum((y - yhat) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        se = np.sqrt(np.diag(pcov))
        ec = float(math.exp(popt[2]))
        fits[name] = {
            "n_per_dose": block["n"][name],
            "bottom": float(popt[0]), "top": float(popt[1]), "EC50_uM": ec, "hill": float(popt[3]),
            "se_EC50": float(ec * se[2]), "se_top": float(se[1]), "se_hill": float(se[3]),
            "R2": 1 - ss_res / ss_tot,
            "at_10uM": float(y[-1]),
            "fraction_of_WT_at_10uM": float(y[-1] / block["WT"][-1]),
        }
    for name, rec in fits.items():
        rec["top_fraction_of_WT"] = rec["top"] / fits["WT"]["top"]
        rec["EC50_ratio_vs_WT"] = rec["EC50_uM"] / fits["WT"]["EC50_uM"]
    return fits


def main():
    obs = load_observations()
    f2 = obs["fig2_delta_isc_uA"]
    f4 = obs["fig4"]
    results = {
        "fig2": {
            "summaries": {k: {"n": len(v), "mean": mean(v), "sd": sd(v), "sem": sem(v)}
                          for k, v in f2.items() if k != "unit"},
            "anova": anova([f2["F312del/F508del"], f2["F508del/WT"], f2["WT/WT"]]),
            "F312del_het_vs_WT": welch(f2["F312del/F508del"], f2["WT/WT"]),
        },
        "fig4": {},
        "fig5": {
            "amplitude_anova": anova(list(obs["fig5_amplitude"].values())),
            "Po_anova": anova(list(obs["fig5_Po"].values())),
            "by_dose": {},
        },
        "fig6": {
            "hek": {k: {"n": len(v), "mean": mean(v), "sd": sd(v)} for k, v in obs["fig6_hek_bandC_fraction"].items()},
            "hek_anova": anova(list(obs["fig6_hek_bandC_fraction"].values())),
            "hek_F312del_vs_WT": welch(obs["fig6_hek_bandC_fraction"]["F312del"], obs["fig6_hek_bandC_fraction"]["WT"]),
            "cfbe": {k: {"n": len(v), "mean": mean(v), "sd": sd(v)} for k, v in obs["fig6_cfbe_bandC_fraction"].items()},
            "cfbe_C1_vs_WT": welch(obs["fig6_cfbe_bandC_fraction"]["F312del_C1"], obs["fig6_cfbe_bandC_fraction"]["WT"]),
            "cfbe_C2_vs_WT": welch(obs["fig6_cfbe_bandC_fraction"]["F312del_C2"], obs["fig6_cfbe_bandC_fraction"]["WT"]),
        },
        "fig7": fit_fig7(obs),
        "structure_F312_to_ligand": ligand_contacts(),
    }
    for endpoint, key in [("amplitude", "amplitude"), ("Po", "Po"), ("MBD", "MBD"), ("IBI", "IBI")]:
        a, b = f4[f"{key}_F312del"], f4[f"{key}_WT"]
        rec = welch(a, b)
        rec["perm_p"] = perm_p(a, b)
        rec["ratio_F_over_WT"] = mean(a) / mean(b)
        results["fig4"][endpoint] = rec
    for dose, vals in obs["fig5_Po"].items():
        results["fig5"]["by_dose"][dose] = {
            "Po_n": len(vals), "Po_mean": mean(vals), "Po_sd": sd(vals),
            "amplitude_mean": mean(obs["fig5_amplitude"][dose]),
            "amplitude_n": len(obs["fig5_amplitude"][dose]),
        }
    def conv(o):
        if isinstance(o, dict):
            return {k: conv(v) for k, v in o.items()}
        if isinstance(o, list):
            return [conv(v) for v in o]
        if isinstance(o, float):
            return float(f"{o:.8g}")
        return o
    out = ROOT / "results.json"
    out.write_text(json.dumps(conv(results), indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
