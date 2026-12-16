"""Analyze donor-paired salbutamol perturbations in human airway smooth muscle.

Inputs are the GEO-supplied per-sample FPKM matrices, not the authors' DE files.
"""
from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/app")
OUT = ROOT / "analysis"
OUT.mkdir(exist_ok=True)


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    vals = p[ok]
    order = np.argsort(vals)
    ranked = vals[order] * len(vals) / np.arange(1, len(vals) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    fixed = np.empty_like(ranked)
    fixed[order] = np.minimum(ranked, 1)
    q[ok] = fixed
    return q


def parse_samples(path):
    samples = {}
    current = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("^SAMPLE = "):
            current = line.split(" = ", 1)[1]
            samples[current] = {}
        elif current and line.startswith("!Sample_"):
            key, value = line.split(" = ", 1)
            samples[current].setdefault(key, []).append(value)
    return samples


def load_fpkm(gse):
    path = ROOT / "data" / f"{gse}_All_Sample_FPKM_Matrix.txt.gz"
    # GSE52778's first nine metadata fields are space-delimited and its sample
    # fields tab-delimited; whitespace parsing handles both without ambiguity.
    raw = pd.read_csv(path, sep=r"\s+", low_memory=False)
    metadata_cols = [
        "gene_id", "tracking_id", "class_code", "nearest_ref_id", "gene_short_name",
        "tss_id", "locus", "length", "coverage",
    ]
    value_cols = [
        c for c in raw
        if c not in metadata_cols and (c.startswith("S-") or re.search(r"LL\d+$", c))
    ]
    long = raw.melt(
        id_vars=metadata_cols, value_vars=value_cols,
        var_name="sample_id", value_name="FPKM",
    )
    long["FPKM"] = pd.to_numeric(long["FPKM"], errors="coerce")
    return raw, long


def paired_contrast(wide, condition, baseline, label):
    """Return donor-paired log2(FPKM+1) effects for every gene, vectorized."""
    # Sum isoforms only when multiple rows map to the same gene symbol.
    agg = wide.groupby(["gene_short_name", "donor", "treatment"])["FPKM"].sum()
    treatment = agg.xs(condition, level="treatment").unstack("donor")
    base = agg.xs(baseline, level="treatment").unstack("donor")
    genes = treatment.index.intersection(base.index)
    donors = treatment.columns.intersection(base.columns)
    t = treatment.loc[genes, donors]
    b = base.loc[genes, donors]
    effects = np.log2(t + 1) - np.log2(b + 1)
    arr = effects.to_numpy(dtype=float)
    n = np.sum(np.isfinite(arr), axis=1)
    mean = np.nanmean(arr, axis=1)
    sd = np.nanstd(arr, axis=1, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        tstat = mean / (sd / np.sqrt(n))
    test = stats.ttest_1samp(arr, 0, axis=1, nan_policy="omit")
    result = pd.DataFrame({
        "contrast": label, "gene": effects.index, "n_donors": n,
        "mean_log2_effect": mean, "sd_log2_effect": sd,
        "t": test.statistic, "p": test.pvalue,
    })
    result = pd.concat(
        [result, effects.add_prefix("effect_").set_axis(result.index).reset_index(drop=True)],
        axis=1,
    )
    result = result[n >= 2].reset_index(drop=True)
    result["FDR"] = bh(result["p"])
    return result


def unpaired_contrast(wide, condition, baseline, label):
    """Two-group Welch comparison; valid when library-to-donor labels are unknown."""
    agg = wide.groupby(["gene_short_name", "donor", "treatment"])["FPKM"].sum()
    treatment = np.log2(agg.xs(condition, level="treatment").unstack("donor") + 1)
    base = np.log2(agg.xs(baseline, level="treatment").unstack("donor") + 1)
    genes = treatment.index.intersection(base.index)
    donors = treatment.columns.union(base.columns)
    t = treatment.reindex(index=genes, columns=donors)
    b = base.reindex(index=genes, columns=donors)
    mean_t = t.mean(axis=1, skipna=True)
    mean_b = b.mean(axis=1, skipna=True)
    effect = mean_t - mean_b
    test = stats.ttest_ind(t.to_numpy(), b.to_numpy(), axis=1,
                           equal_var=False, nan_policy="omit")
    result = pd.DataFrame({
        "contrast": label, "gene": genes,
        "n_donors": t.notna().sum(axis=1) + b.notna().sum(axis=1),
        "n_treatment": t.notna().sum(axis=1), "n_baseline": b.notna().sum(axis=1),
        "mean_log2_effect": effect, "t": test.statistic, "p": test.pvalue,
    })
    result = result[(result["n_treatment"] >= 2) & (result["n_baseline"] >= 2)]
    result["FDR"] = bh(result["p"])
    return result.reset_index(drop=True)


def main():
    # GSE58434: 18 donors, three treatments per donor.
    _, long58 = load_fpkm("GSE58434")
    meta58 = parse_samples(ROOT / "data" / "GSE58434_samples.soft.txt")
    records = []
    for gsm, fields in meta58.items():
        chars = dict(x.split(": ", 1) for x in fields["!Sample_characteristics_ch1"])
        records.append({
            "sample_id": fields["!Sample_title"][0],
            "gsm": gsm,
            "donor": chars["donor"],
            "disease": chars["disease"],
            "treatment": chars["treatment"],
        })
    design58 = pd.DataFrame(records)
    assert design58["sample_id"].is_unique
    long58 = long58.merge(design58, on="sample_id", how="inner", validate="many_to_one")
    assert long58["sample_id"].notna().all()
    assert long58["sample_id"].nunique() == 51
    # Collapse gene-level records to one value per gene/donor/treatment.
    sample_gene = (
        long58.groupby(["gene_short_name", "donor", "disease", "treatment"], as_index=False)
        ["FPKM"].sum()
    )
    counts = sample_gene.groupby("donor")["treatment"].nunique()
    assert len(counts) == 18 and (counts >= 2).all() and (counts <= 3).all()
    assert (sample_gene.groupby("treatment")["donor"].nunique()[["Baseline", "Albuterol"]] == 18).all()
    sample_gene.to_csv(OUT / "GSE58434_gene_donor_treatment_fpkm.tsv", sep="\t", index=False)
    design58.to_csv(OUT / "GSE58434_design.tsv", sep="\t", index=False)

    # Pre-specify an expression filter using untreated samples only.
    baseline = sample_gene[sample_gene["treatment"] == "Baseline"]
    baseline_medians = baseline.groupby("gene_short_name")["FPKM"].median()
    expressed = baseline_medians[baseline_medians >= 1].index
    sample_gene_de = sample_gene[sample_gene["gene_short_name"].isin(expressed)]
    sal = paired_contrast(sample_gene_de, "Albuterol", "Baseline", "salbutamol_vs_baseline")
    vitd = paired_contrast(sample_gene_de, "Vitamin-D", "Baseline", "vitaminD_vs_baseline")
    drug_specific = paired_contrast(sample_gene_de, "Albuterol", "Vitamin-D", "salbutamol_vs_vitaminD")
    sal.to_csv(OUT / "GSE58434_salbutamol_vs_baseline.tsv", sep="\t", index=False)
    vitd.to_csv(OUT / "GSE58434_vitaminD_vs_baseline.tsv", sep="\t", index=False)
    drug_specific.to_csv(OUT / "GSE58434_salbutamol_vs_vitaminD.tsv", sep="\t", index=False)

    # Expression of receptor subtypes at baseline, with donor as the unit.
    receptors = ["ADRB1", "ADRB2", "ADRB3"]
    baseline = sample_gene[sample_gene["treatment"] == "Baseline"]
    receptor_rows = baseline[baseline["gene_short_name"].isin(receptors)]
    receptor_rows.to_csv(OUT / "GSE58434_receptor_baseline_expression.tsv", sep="\t", index=False)
    expression_summary = []
    for gene in receptors:
        vals = receptor_rows.loc[receptor_rows["gene_short_name"] == gene, "FPKM"]
        expression_summary.append({
            "gene": gene, "n_donors": len(vals), "median_FPKM": vals.median(),
            "mean_FPKM": vals.mean(), "q25_FPKM": vals.quantile(.25),
            "q75_FPKM": vals.quantile(.75), "min_FPKM": vals.min(), "max_FPKM": vals.max(),
            "n_donors_FPKM_gt_0": int((vals > 0).sum()),
            "n_donors_FPKM_ge_1": int((vals >= 1).sum()),
        })
    pd.DataFrame(expression_summary).to_csv(OUT / "GSE58434_receptor_expression_summary.tsv", sep="\t", index=False)

    # Disease modification: test the per-donor salbutamol effect between diagnoses.
    effect_cols = [c for c in sal if c.startswith("effect_")]
    donor_disease = design58.drop_duplicates("donor").set_index("donor")["disease"]
    interaction_rows = []
    for _, row in sal.iterrows():
        effects = row[effect_cols].dropna().astype(float)
        groups = effects.index.str.replace("effect_", "", regex=False)
        a = effects[groups.map(donor_disease) == "Asthma"]
        c = effects[groups.map(donor_disease) == "Control"]
        test = stats.ttest_ind(a, c, equal_var=False)
        interaction_rows.append({
            "gene": row["gene"], "n_asthma": len(a), "n_control": len(c),
            "asthma_mean_log2_effect": a.mean(), "control_mean_log2_effect": c.mean(),
            "difference_asthma_minus_control": a.mean() - c.mean(),
            "p": test.pvalue,
        })
    interaction = pd.DataFrame(interaction_rows)
    interaction["FDR"] = bh(interaction["p"])
    interaction.to_csv(OUT / "GSE58434_asthma_control_salbutamol_interaction.tsv", sep="\t", index=False)

    # Replication in GSE52778, four additional donors, albuterol versus untreated.
    _, long52 = load_fpkm("GSE52778")
    # Sample names in this matrix are LL## rather than GSM titles. Map by GSM order
    # from the SOFT sample records to the four columns within each treatment block.
    value_cols = long52["sample_id"].drop_duplicates().tolist()
    assert len(value_cols) == 16
    # The LL library labels cannot be linked unambiguously to the four GEO donor
    # names. Treatment blocks are explicit, however. Use each library as its own
    # unit and perform unpaired 4-versus-4 inference instead of guessing pairings.
    treatment_map = {
        "Dex": "Dexamethasone", "Alb": "Albuterol",
        "Untreated": "Untreated", "Alb_Dex": "Albuterol_Dexamethasone",
    }
    long52["donor"] = long52["sample_id"]
    long52["treatment"] = long52["sample_id"].str.split("_LL").str[0].map(treatment_map)
    assert long52["treatment"].notna().all()
    sample_gene52 = long52.groupby(
        ["gene_short_name", "donor", "treatment"], as_index=False
    )["FPKM"].sum()
    baseline52 = sample_gene52[sample_gene52["treatment"] == "Untreated"]
    med52 = baseline52.groupby("gene_short_name")["FPKM"].median()
    expressed52 = med52[med52 >= 1].index
    sample_gene52_de = sample_gene52[sample_gene52["gene_short_name"].isin(expressed52)]
    sal52 = unpaired_contrast(sample_gene52_de, "Albuterol", "Untreated", "salbutamol_vs_baseline")
    sal52.to_csv(OUT / "GSE52778_salbutamol_vs_baseline.tsv", sep="\t", index=False)
    sample_gene52.to_csv(OUT / "GSE52778_gene_donor_treatment_fpkm.tsv", sep="\t", index=False)

    # Donor-set convergence: correlate common gene effect sizes and replicate top hits.
    merged = sal[["gene", "mean_log2_effect", "FDR"]].merge(
        sal52[["gene", "mean_log2_effect", "FDR"]],
        on="gene", suffixes=("_GSE58434", "_GSE52778"),
    )
    merged = merged[np.isfinite(merged["mean_log2_effect_GSE58434"]) &
                    np.isfinite(merged["mean_log2_effect_GSE52778"])]
    pearson = stats.pearsonr(merged["mean_log2_effect_GSE58434"],
                             merged["mean_log2_effect_GSE52778"])
    spearman = stats.spearmanr(merged["mean_log2_effect_GSE58434"],
                               merged["mean_log2_effect_GSE52778"])
    merged.to_csv(OUT / "salbutamol_effect_convergence.tsv", sep="\t", index=False)

    summary = {
        "GSE58434_donors": int(sample_gene["donor"].nunique()),
        "GSE58434_asthma_donors": int((donor_disease == "Asthma").sum()),
        "GSE58434_control_donors": int((donor_disease == "Control").sum()),
        "GSE52778_donors": int(
            sample_gene52.loc[sample_gene52["treatment"] == "Albuterol", "donor"].nunique()
        ),
        "GSE58434_salbutamol_genes_tested": int(len(sal)),
        "GSE58434_salbutamol_FDR_lt_0.05": int((sal["FDR"] < .05).sum()),
        "GSE58434_salbutamol_FDR_lt_0.05_and_abs_log2FC_ge_1": int(
            ((sal["FDR"] < .05) & (sal["mean_log2_effect"].abs() >= 1)).sum()),
        "GSE58434_vitaminD_FDR_lt_0.05": int((vitd["FDR"] < .05).sum()),
        "GSE58434_salbutamol_vs_vitaminD_FDR_lt_0.05": int((drug_specific["FDR"] < .05).sum()),
        "asthma_control_interaction_FDR_lt_0.05": int((interaction["FDR"] < .05).sum()),
        "effect_pearson_r": pearson.statistic,
        "effect_pearson_p": pearson.pvalue,
        "effect_spearman_rho": spearman.statistic,
        "effect_spearman_p": spearman.pvalue,
        "common_genes_effect_correlation": int(len(merged)),
        "expression_filter": "untreated median FPKM >= 1 within each series",
    }
    treatment_merge = sal[["gene", "mean_log2_effect"]].merge(
        vitd[["gene", "mean_log2_effect"]], on="gene", suffixes=("_salbutamol", "_vitaminD")
    )
    treatment_corr = stats.pearsonr(
        treatment_merge["mean_log2_effect_salbutamol"],
        treatment_merge["mean_log2_effect_vitaminD"],
    )
    summary["salbutamol_vitaminD_effect_pearson_r"] = treatment_corr.statistic
    summary["salbutamol_vitaminD_effect_pearson_p"] = treatment_corr.pvalue
    disease_merge = interaction[["gene", "asthma_mean_log2_effect", "control_mean_log2_effect"]]
    disease_corr = stats.pearsonr(
        disease_merge["asthma_mean_log2_effect"], disease_merge["control_mean_log2_effect"]
    )
    summary["asthma_control_salbutamol_effect_pearson_r"] = disease_corr.statistic
    summary["asthma_control_salbutamol_effect_pearson_p"] = disease_corr.pvalue
    top_hit = sal[(sal["FDR"] < .05) & (sal["mean_log2_effect"].abs() >= 1)]
    top_hit_merged = top_hit[["gene", "mean_log2_effect"]].merge(
        sal52[["gene", "mean_log2_effect"]], on="gene", suffixes=("_GSE58434", "_GSE52778")
    )
    same_sign = np.sign(top_hit_merged["mean_log2_effect_GSE58434"]) == np.sign(
        top_hit_merged["mean_log2_effect_GSE52778"]
    )
    summary["top_hit_genes_used_for_sign_check"] = int(len(top_hit_merged))
    summary["top_hit_genes_same_effect_sign_in_GSE52778"] = int(same_sign.sum())
    top = sal[sal["FDR"] < .05].copy()
    top["abs_effect"] = top["mean_log2_effect"].abs()
    top = top.sort_values("abs_effect", ascending=False).head(30)
    top[["gene", "mean_log2_effect", "FDR"]].to_csv(OUT / "GSE58434_top_salbutamol_genes.tsv", sep="\t", index=False)
    # Specific top genes useful for biological interpretation.
    genes = ["ADRB2", "ADRB1", "ADRB3", "NR4A1", "NR4A2", "NR4A3", "FOSB", "PER1", "CREM", "PDE4B", "PDE4D"]
    sal[sal["gene"].isin(genes)].to_csv(OUT / "GSE58434_selected_gene_effects.tsv", sep="\t", index=False)
    sal52[sal52["gene"].isin(genes)].to_csv(OUT / "GSE52778_selected_gene_effects.tsv", sep="\t", index=False)
    (OUT / "asm_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print("\nReceptor expression:")
    print(pd.DataFrame(expression_summary).to_string(index=False))
    print("\nTop salbutamol effects:")
    print(top[["gene", "mean_log2_effect", "FDR"]].to_string(index=False))
    print("\nSelected gene effects GSE58434:")
    print(sal[sal["gene"].isin(genes)][["gene", "mean_log2_effect", "FDR"]].to_string(index=False))


if __name__ == "__main__":
    main()
