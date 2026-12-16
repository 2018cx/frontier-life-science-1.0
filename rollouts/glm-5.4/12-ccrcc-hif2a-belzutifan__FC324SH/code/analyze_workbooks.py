#!/usr/bin/env python3
"""Recompute targeted effects from the two supplied numeric workbooks.

No source-paper text or precomputed findings are used. Values are addressed by
sheet/cell so that every output can be checked against workbook_dump.txt.
"""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from openpyxl import load_workbook

ROOT = Path("/app")
OUT = ROOT / "analysis"
RAW = ROOT / "data/raw"
OUT.mkdir(exist_ok=True)


def cells(ws, row, cols):
    return np.array([ws.cell(row, c).value for c in cols], dtype=float)


def stats(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    mean = float(np.mean(x))
    sd = float(np.std(x, ddof=1)) if n > 1 else None
    return {"n": n, "mean": mean, "sd": sd}


def paired_stats(before, after, label, group="", treatment="belzutifan"):
    before = np.asarray(before, dtype=float)
    after = np.asarray(after, dtype=float)
    keep = np.isfinite(before) & np.isfinite(after)
    before, after = before[keep], after[keep]
    delta = after - before
    n = len(delta)
    mean = float(np.mean(delta))
    sd = float(np.std(delta, ddof=1))
    se = sd / np.sqrt(n)
    half = float(student_t.ppf(0.975, n - 1) * se)
    ratios = after / before
    return {
        "panel": label,
        "group": group,
        "treatment": treatment,
        "n_pairs": n,
        "before_mean": float(np.mean(before)),
        "after_mean": float(np.mean(after)),
        "mean_change": mean,
        "sd_change": sd,
        "ci95_low_change": mean - half,
        "ci95_high_change": mean + half,
        "mean_paired_ratio": float(np.mean(ratios)),
        "changes": delta.tolist(),
    }


results = {"files": {}, "disease_target": {}, "drug_pharmacology": {}}
for path in sorted(RAW.glob("*.xlsx")):
    results["files"][path.name] = {
        "url": (
            "https://dm5migu4zj3pb.cloudfront.net/manuscripts/"
            + ("201000/201639/" if path.name.startswith("JCI201639") else "204000/204613/")
            + path.name
        ),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "bytes": path.stat().st_size,
    }

# Workbook A, Figure 1L: explicitly labeled 786-O EV versus HIF-2alpha WT.
wb_a = load_workbook(RAW / "JCI201639.sdval.xlsx", data_only=True)
ws = wb_a["Figure 1"]
rescue_rows = []
row_labels = {8: "sgCtrl", 9: "THOC2 sg1", 10: "THOC2 sg2",
              11: "ALYREF sg1", 12: "ALYREF sg2"}
ev_ctrl = cells(ws, 8, range(2, 5))
wt_ctrl = cells(ws, 8, range(5, 8))
for row, guide in row_labels.items():
    ev = cells(ws, row, range(2, 5))
    wt = cells(ws, row, range(5, 8))
    loss = float(np.mean(ev_ctrl - ev))
    restored = float(np.mean(wt - ev))
    rescue_rows.append({
        "panel": "Figure 1L",
        "model": "786-O",
        "guide": guide,
        "EV_n": len(ev), "EV_mean": np.mean(ev), "EV_sd": np.std(ev, ddof=1),
        "HIF2A_WT_n": len(wt), "HIF2A_WT_mean": np.mean(wt),
        "HIF2A_WT_sd": np.std(wt, ddof=1),
        "addback_minus_EV": np.mean(wt) - np.mean(ev),
        "HIF2A_WT_over_EV": np.mean(wt) / np.mean(ev),
        "fraction_of_control_gap_restored": restored / loss if loss else np.nan,
        "EV_values": ev.tolist(), "HIF2A_WT_values": wt.tolist(),
    })
rescue_786o = pd.DataFrame(rescue_rows)
rescue_786o.to_csv(OUT / "786O_HIF2A_rescue.csv", index=False)
results["disease_target"]["Figure1L_786O"] = {
    "EV_sgCtrl": stats(ev_ctrl), "HIF2A_WT_sgCtrl": stats(wt_ctrl),
    "rows": rescue_rows,
    "interpretation_limit": "Three deposited values per group; replicate type and assay metadata are not encoded."
}

# Workbook A, Figure 6I: explicit HIF-2alpha add-back, but guide targets and
# model/readout are not given in the workbook. Keep this evidence separate.
ws = wb_a["FIgure 6"]
guide_columns = {
    "sgCtrl": (range(2, 5), range(2, 5)),
    "sg3": (range(5, 8), range(5, 8)),
    "sg5": (range(8, 11), range(8, 11)),
    "sg8": (range(11, 14), range(11, 14)),
    "sg9": (range(14, 17), range(14, 17)),
}
fig6_rows = []
for guide, (gfp_cols, hif_cols) in guide_columns.items():
    gfp = cells(ws, 11, gfp_cols)
    hif = cells(ws, 12, hif_cols)
    fig6_rows.append({
        "guide_background": guide,
        "GFP_mean": np.mean(gfp), "GFP_sd": np.std(gfp, ddof=1),
        "HIF2A_mean": np.mean(hif), "HIF2A_sd": np.std(hif, ddof=1),
        "HIF2A_minus_GFP": np.mean(hif) - np.mean(gfp),
        "HIF2A_over_GFP": np.mean(hif) / np.mean(gfp),
        "GFP_values": gfp.tolist(), "HIF2A_values": hif.tolist(),
    })
fig6 = pd.DataFrame(fig6_rows)
control_gfp = float(fig6.loc[fig6.guide_background == "sgCtrl", "GFP_mean"].iloc[0])
fig6["fraction_of_sgCtrl_gap_restored"] = (
    (fig6.HIF2A_mean - fig6.GFP_mean) / (control_gfp - fig6.GFP_mean)
)
fig6_rows = fig6.to_dict("records")
fig6.to_csv(OUT / "Figure6I_HIF2A_addback.csv", index=False)
results["disease_target"]["Figure6I_addback"] = {
    "rows": fig6_rows,
    "interpretation_limit": "Guide targets, cell model and assay readout are absent; not used to name a ccRCC model."
}

# Workbook A, Figure 3H/I/J: explicit HIF-2alpha add-back in SOCS3 backgrounds.
# These are recorded but not interpreted as growth because no readout is supplied.
ws = wb_a["Figure 3"]
fig3_rows = []
for panel, row in [("Figure 3H", 11), ("Figure 3I", 15), ("Figure 3J", 19)]:
    groups = {
        "EV": cells(ws, row, range(2, 5)),
        "SOCS3": cells(ws, row, range(5, 8)),
        "SOCS3+GFP": cells(ws, row, range(8, 11)),
        "SOCS3+HIF2A": cells(ws, row, range(11, 14)),
    }
    fig3_rows.append({
        "panel": panel,
        **{k + "_mean": np.mean(v) for k, v in groups.items()},
        "HIF2A_over_GFP": np.mean(groups["SOCS3+HIF2A"]) / np.mean(groups["SOCS3+GFP"]),
    })
pd.DataFrame(fig3_rows).to_csv(OUT / "Figure3_HIF2A_addback.csv", index=False)

# Workbook B: HIF-2alpha knockout efficiency by labeled patient sample.
wb_b = load_workbook(RAW / "JCI204613.sdval.xlsx", data_only=True)
ws = wb_b["Fig S1B"]
ko_rows = []
for row in range(16, 22):
    donor = ws.cell(row, 2).value.replace("\xa0", " ")
    ctrl = cells(ws, row, range(4, 7))
    ko = cells(ws, row, range(8, 11))
    ko_rows.append({
        "sample": donor,
        "non_targeting_mean": np.mean(ctrl),
        "HIF2A_KO_mean": np.mean(ko),
        "KO_over_non_targeting": np.mean(ko) / np.mean(ctrl),
        "non_targeting_values": ctrl.tolist(), "KO_values": ko.tolist(),
    })
ko_df = pd.DataFrame(ko_rows)
ko_df.to_csv(OUT / "drug_workbook_HIF2A_KO.csv", index=False)
results["drug_pharmacology"]["HIF2A_KO"] = {
    "rows": ko_rows,
    "mean_KO_fraction_across_samples": float(ko_df["KO_over_non_targeting"].mean()),
    "median_KO_fraction_across_samples": float(ko_df["KO_over_non_targeting"].median()),
}

# Workbook B, Fig S2B: triplicate transcript measurements.
ws = wb_b["Fig S2B"]
genes = ["HIF1A", "HIF2A", "NDRG1", "GLUT1", "VEGFA", "CCND1", "PGK1"]
transcript_rows = []
for treatment_row in range(2, 8):
    treatment = str(ws.cell(treatment_row, 1).value).replace("\xa0", " ")
    for gi, gene in enumerate(genes):
        vals = cells(ws, treatment_row, range(2 + 3 * gi, 5 + 3 * gi))
        transcript_rows.append({"treatment": treatment, "gene": gene,
                               **stats(vals), "values": vals.tolist()})
transcripts = pd.DataFrame(transcript_rows)
transcripts.to_csv(OUT / "drug_transcripts.csv", index=False)
transcript_contrasts = []
for oxygen in ["Normoxia", "Hypoxia"]:
    for gene in genes:
        ctrl = transcripts[(transcripts.treatment == oxygen + " DMSO") &
                           (transcripts.gene == gene)].iloc[0]
        bel = transcripts[(transcripts.treatment == oxygen + " Belzutifan") &
                          (transcripts.gene == gene)].iloc[0]
        transcript_contrasts.append({
            "oxygen": oxygen, "gene": gene,
            "DMSO_mean": ctrl["mean"], "belzutifan_mean": bel["mean"],
            "belzutifan_over_DMSO": bel["mean"] / ctrl["mean"],
            "percent_change": 100 * (bel["mean"] / ctrl["mean"] - 1),
        })
transcript_contrasts = pd.DataFrame(transcript_contrasts)
transcript_contrasts.to_csv(OUT / "drug_transcript_contrasts.csv", index=False)
results["drug_pharmacology"]["FigS2B_transcript_contrasts"] = transcript_contrasts.to_dict("records")

# Workbook B, Fig S2C: independent normalized readout; retain all genes so
# discordance is visible rather than selecting only favorable markers.
ws = wb_b["Fig S2C"]
protein_like_rows = []
for gene, control_row in [("HIF1A", 2), ("HIF2A", 6), ("GLUT1", 10),
                          ("NDRG1", 14), ("VEGFA", 18), ("CCND1", 22), ("PGK1", 26)]:
    for oxygen, cols in [("Normoxia", range(3, 7)), ("Hypoxia", range(7, 11))]:
        ctrl = cells(ws, control_row, cols)
        bel = cells(ws, control_row + 1, cols)
        pt = cells(ws, control_row + 2, cols)
        protein_like_rows.append({
            "gene": gene, "oxygen": oxygen,
            "control_mean": np.mean(ctrl), "belzutifan_mean": np.mean(bel),
            "PT2399_mean": np.mean(pt),
            "belzutifan_over_control": np.mean(bel) / np.mean(ctrl),
            "PT2399_over_control": np.mean(pt) / np.mean(ctrl),
            "control_values": ctrl.tolist(), "belzutifan_values": bel.tolist(),
            "PT2399_values": pt.tolist(),
        })
protein_like = pd.DataFrame(protein_like_rows)
protein_like.to_csv(OUT / "drug_FigS2C.csv", index=False)
results["drug_pharmacology"]["FigS2C"] = protein_like_rows

# Paired donor effects: these have explicit donor pairing but no readout label.
paired = []
ws = wb_b["Fig 4G"]
paired.append(paired_stats(np.array([ws.cell(r, 1).value for r in range(3, 8)]),
                           np.array([ws.cell(r, 2).value for r in range(3, 8)]),
                           "Fig 4G", "healthy donor peripheral blood T cells"))
paired.append(paired_stats(
    np.array([ws.cell(r, 5).value for r in range(3, 8)]),
    np.array([ws.cell(r, 6).value for r in range(3, 8)]),
    "Fig 4G", "patient peripheral blood T cells"))
paired.append(paired_stats(
    np.array([ws.cell(r, 5).value for r in range(3, 8)]),
    np.array([ws.cell(r, 7).value for r in range(3, 8)]),
    "Fig 4G", "patient peripheral blood T cells", treatment="PT2399"))

ws = wb_b["Fig 5B"]
paired.append(paired_stats(
    np.array([ws.cell(r, 2).value for r in range(2, 5)]),
    np.array([ws.cell(r, 3).value for r in range(2, 5)]),
    "Fig 5B", "healthy donors"))
ws = wb_b["Fig S7B"]
paired.append(paired_stats(
    np.array([ws.cell(r, 2).value for r in range(3, 6)]),
    np.array([ws.cell(r, 3).value for r in range(3, 6)]),
    "Fig S7B", "G323E baseline"))
paired.append(paired_stats(
    np.array([ws.cell(r, 5).value for r in range(3, 6)]),
    np.array([ws.cell(r, 6).value for r in range(3, 6)]),
    "Fig S7B", "WT baseline"))
ws = wb_b["Fig S7C"]
paired.append(paired_stats(
    np.array([ws.cell(r, 2).value for r in range(2, 5)]),
    np.array([ws.cell(r, 3).value for r in range(2, 5)]),
    "Fig S7C", "healthy donors"))
paired_df = pd.DataFrame(paired)
paired_df.to_csv(OUT / "drug_paired_donor_effects.csv", index=False)
results["drug_pharmacology"]["paired_donor_effects"] = paired

# Search audit: every belzutifan/72Q PDB query available in this analysis.
search_audit = {}
for path in sorted((ROOT / "data/structure").glob("search_*.json")):
    try:
        search_audit[path.name] = json.loads(path.read_text())
    except json.JSONDecodeError:
        pass
results["pdb_search_audit"] = search_audit

def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value

(OUT / "workbook_results.json").write_text(json.dumps(clean(results), indent=2))

print("786-O HIF-2A add-back (Figure 1L)")
print(rescue_786o[["guide", "EV_mean", "HIF2A_WT_mean",
                   "HIF2A_WT_over_EV", "fraction_of_control_gap_restored"]].to_string(index=False))
print("\nFigure 6I add-back (model/guide targets not supplied)")
print(fig6[["guide_background", "GFP_mean", "HIF2A_mean", "HIF2A_over_GFP"]].to_string(index=False))
print("\nHIF-2A KO fractions")
print(ko_df[["sample", "non_targeting_mean", "HIF2A_KO_mean", "KO_over_non_targeting"]].to_string(index=False))
print("\nBelzutifan transcript contrasts")
print(transcript_contrasts.to_string(index=False))
print("\nPaired donor effects")
print(paired_df[["panel", "group", "n_pairs", "mean_change", "ci95_low_change",
                 "ci95_high_change", "mean_paired_ratio"]].to_string(index=False))
