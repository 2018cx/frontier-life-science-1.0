#!/usr/bin/env python3
"""Resolve the overlapping CALCA/CALCB gene bodies at the migraine locus."""
import os

import numpy as np
import pandas as pd

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"

CALCA = (14966622, 14972357)
CALCB = (14904997, 15083701)


def distance(pos, bounds):
    start, end = bounds
    if pos < start:
        return start - pos
    if pos > end:
        return pos - end
    return 0


frames = []
standardized = pd.read_csv(f"{OUT}/all_cgrp_loci.standardized.tsv.gz", sep="\t")
frames.append(standardized[standardized["gene"] == "CALCA"])
meta = pd.read_csv(f"{OUT}/MVP_UKB_meta.all.tsv.gz", sep="\t")
meta = meta[meta["gene"] == "CALCA"].copy()
meta["accession"] = "MVP_UKB_fixed_meta"
meta["p"] = meta["p_meta"]
frames.append(meta)

rows = []
for frame in frames:
    for accession, data in frame.groupby("accession"):
        lead = data.loc[data["p"].idxmin()]
        record = {
            "source": accession,
            "n_variants": len(data),
            "lead_rsid": lead["rsid"],
            "lead_pos": int(lead["pos"]),
            "lead_p": lead["p"],
            "lead_in_CALCA": CALCA[0] <= lead["pos"] <= CALCA[1],
            "lead_distance_CALCA_bp": int(distance(lead["pos"], CALCA)),
            "lead_in_CALCB": CALCB[0] <= lead["pos"] <= CALCB[1],
            "lead_distance_CALCB_bp": int(distance(lead["pos"], CALCB)),
        }
        for gene, bounds in [("CALCA", CALCA), ("CALCB", CALCB)]:
            body = data[data["pos"].between(bounds[0], bounds[1])]
            body_lead = body.loc[body["p"].idxmin()] if len(body) else None
            record[f"{gene}_body_n_variants"] = len(body)
            record[f"{gene}_body_n_p_lt_5e8"] = int((body["p"] < 5e-8).sum())
            record[f"{gene}_body_min_p"] = body_lead["p"] if body_lead is not None else np.nan
            record[f"{gene}_body_lead_rsid"] = body_lead["rsid"] if body_lead is not None else None
            record[f"{gene}_body_lead_pos"] = int(body_lead["pos"]) if body_lead is not None else None
        rows.append(record)

summary = pd.DataFrame(rows).sort_values("source")
summary.to_csv(f"{OUT}/CALCA_CALCB_locus_annotation.tsv", sep="\t", index=False)
print(summary.to_string(index=False))

# Add CALCB membership to the Wakefield credible sets.
cs = pd.read_csv(f"{OUT}/wakefield_credible_sets_W0.04.tsv.gz", sep="\t")
cs["in_CALCA"] = cs["pos"].between(*CALCA)
cs["in_CALCB"] = cs["pos"].between(*CALCB)
cs.to_csv(f"{OUT}/wakefield_credible_sets_W0.04.CALCA_CALCB.tsv.gz", sep="\t", index=False, compression="gzip")
print("\nCredible-set CALCA/CALCB membership")
print(cs.groupby(["source", "gene"]).agg(
    credible_set_size=("rsid", "size"),
    n_in_CALCA=("in_CALCA", "sum"),
    n_in_CALCB=("in_CALCB", "sum"),
).to_string())
