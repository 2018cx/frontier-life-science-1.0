import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

meta = pd.read_csv("analysis/data/UCSC_GSE135893_meta.tsv", sep="\t")
counts = pd.read_csv("analysis/results/GSE135893_raw_counts_selected.csv.gz", index_col=0)
assert len(meta) == len(counts) == 114_396
assert np.array_equal(meta.Cell, counts.index)
vector = np.load("analysis/data/GSE135893_TNIK_raw_counts.npy")
assert np.array_equal(vector, counts.TNIK.to_numpy())
assert (vector > 0).sum() == 11_774 and vector.sum() == 14_777

pairs = pd.read_csv("analysis/results/IPF_paired_cell_state.csv")
delta = (pairs.TNIK_myofibroblast_det - pairs.TNIK_referencefibroblast_det).to_numpy()
primary = []
for _, row in pairs.iterrows():
    group = meta[(meta.Sample_Name == row.donor) & (meta.Diagnosis == "IPF")]
    reconstructed = {}
    for state, kinds in [
        ("myofibroblast", ["Myofibroblasts"]),
        ("referencefibroblast", ["Fibroblasts", "PLIN2+ Fibroblasts"]),
    ]:
        selected = group.loc[group.celltype.isin(kinds), "Cell"]
        selected_counts = counts.loc[selected, "TNIK"].to_numpy()
        reconstructed[state] = {
            "cells": len(selected_counts),
            "positive_cells": int((selected_counts > 0).sum()),
            "detection": float((selected_counts > 0).mean()),
        }
        assert len(selected_counts) == row[state + "_cells"]
        assert np.isclose(reconstructed[state]["detection"], row["TNIK_" + state + "_det"])
        if state == "myofibroblast":
            assert reconstructed[state]["cells"] >= 20
    primary.append({"donor": row.donor, **reconstructed})

leave_one_out = []
for omit in range(len(delta)):
    observed = np.delete(delta, omit)
    lo_signs = np.array(list(itertools.product([-1, 1], repeat=len(observed))))
    leave_one_out.append({
        "omitted_donor": pairs.donor.iloc[omit],
        "n": len(observed),
        "mean_delta": float(observed.mean()),
        "all_positive": bool(np.all(observed > 0)),
        "exact_signflip_p": float(np.mean(np.abs(lo_signs @ observed) >= abs(observed.sum()) - 1e-12)),
    })

signs = np.array(list(itertools.product([-1, 1], repeat=len(delta))))
primary_p = float(np.mean(np.abs(signs @ delta) >= abs(delta.sum()) - 1e-12))
rng = np.random.default_rng(20261217)
boot = rng.choice(delta, (100_000, len(delta)), replace=True)
bootstrap = {
    "draws": len(boot),
    "mean": float(boot.mean(axis=1).mean()),
    "percentile_95_CI": np.quantile(boot.mean(axis=1), [0.025, 0.975]).tolist(),
    "P_mean_above_zero_under_donor_resampling": float((boot.mean(axis=1) > 0).mean()),
}
state_test = {
    "donors": len(pairs),
    "mean_delta": float(delta.mean()),
    "exact_signflip_p": primary_p,
    "all_positive": bool(np.all(delta > 0)),
    "leave_one_out": leave_one_out,
    "bootstrap": bootstrap,
    "primary_reconstruction": primary,
}
Path("analysis/results/report_cell_state_audit.json").write_text(json.dumps(state_test, indent=2) + "\n")

bulk = pd.read_csv("analysis/results/GSE32537_sample_statistics.csv")
ipf = bulk[bulk.diagnosis == "IPF"]
control = bulk[bulk.diagnosis == "control"]
assert len(ipf) == 119 and len(control) == 50
bulk_output = {
    "IPF_mean": float(ipf.TNIK.mean()),
    "control_mean": float(control.TNIK.mean()),
    "delta": float(ipf.TNIK.mean() - control.TNIK.mean()),
    "MW_p": float(mannwhitneyu(ipf.TNIK, control.TNIK).pvalue),
    "IPF_marker_TNIK_spearman": spearmanr(ipf.TNIK, ipf.fibroblast_marker_rank_score),
    "marker_MW_p": float(mannwhitneyu(ipf.fibroblast_marker_rank_score, control.fibroblast_marker_rank_score).pvalue),
}
Path("analysis/results/report_bulk_audit.json").write_text(
    json.dumps(bulk_output, default=repr, indent=2) + "\n"
)
print("PRIMARY_COUNTS", json.dumps(primary))
print("CELL_STATE", json.dumps(state_test))
print("BULK", bulk_output)
print("STATUS all numeric assertions passed")
