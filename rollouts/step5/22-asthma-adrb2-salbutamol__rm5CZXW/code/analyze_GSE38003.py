import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests


DATA = Path("/app/data")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)
GENES = [
    "ADRB2", "ADRB1", "GNAS", "ADCY1", "ADCY2", "ADCY3", "ADCY4", "ADCY5",
    "ADCY6", "ADCY7", "ADCY8", "ADCY9", "ADCY10", "PRKACA", "PRKACB", "CREB1",
    "RAPGEF3", "RAPGEF4", "PDE4A", "PDE4B", "PDE4D", "ACTA2", "TAGLN", "MYH11",
    "CNN1", "CALD1", "DES", "MYLK", "MYL9",
]

sample_rows = []
count_rows = []
for path in sorted((DATA / "GSE38003").glob("*_GeneStatus.csv")):
    sample = path.name.split("_")[0]
    counts = pd.read_csv(path, skiprows=4)
    counts.columns = ["gene", "count", "percent_unique", "percent_all", "description"]
    counts = counts.dropna(subset=["gene"])
    counts["count"] = pd.to_numeric(counts["count"])
    sample_rows.append(
        {
            "sample": sample,
            "file": path.name,
            "genes_detected": int((counts["count"] > 0).sum()),
            "total_unique_matching_reads": int(counts["count"].sum()),
            "sum_percent_all_reads": float(pd.to_numeric(counts["percent_all"]).sum()),
        }
    )
    count_rows.append(counts.set_index("gene")["count"].rename(sample))

counts = pd.concat(count_rows, axis=1).fillna(0).astype(int)
counts.index.name = "gene"
counts.columns.name = "sample"
counts = counts.reindex(sorted(set(counts.index) | set(GENES)), fill_value=0)
sdrf = pd.read_csv(DATA / "E-GEOD-38003.sdrf.txt", sep="\t")
metadata = sdrf[["Source Name", "Characteristics [health status]", "Characteristics [organism part]"]].copy()
metadata.columns = ["sample", "health_status", "organism_part"]
metadata["sample"] = metadata["sample"].str.split().str[0]
metadata = metadata.set_index("sample").loc[counts.columns].reset_index()
metadata["asthma"] = (metadata["health_status"] == "Atopic asthma").astype(int)
metadata["atopy"] = metadata["health_status"].isin(["Atopic asthma", "Atopic healthy control"]).astype(int)

positive_genes = counts[(counts > 0).all(axis=1)]
geometric_means = np.exp(np.log(positive_genes.clip(lower=1)).mean(axis=1))
size_factors = (positive_genes.div(geometric_means, axis=0)).median(axis=0)
size_factors = size_factors / np.exp(np.log(size_factors).mean())
normalized_counts = counts.div(size_factors, axis=1)
cpm = normalized_counts.div(normalized_counts.sum(axis=0), axis=1) * 1e6

sample_output = metadata.copy()
sample_output["size_factor"] = sample_output["sample"].map(size_factors)
sample_output["total_unique_matching_reads"] = sample_output["sample"].map(pd.DataFrame(sample_rows).set_index("sample")["total_unique_matching_reads"])
for gene in GENES:
    sample_output[f"{gene}_count"] = sample_output["sample"].map(counts.loc[gene])
    sample_output[f"{gene}_CPM"] = sample_output["sample"].map(cpm.loc[gene])
sample_output.to_csv(OUT / "GSE38003_sample_expression.tsv", sep="\t", index=False)
counts.to_csv(OUT / "GSE38003_counts.tsv", sep="\t")
cpm.to_csv(OUT / "GSE38003_CPM.tsv", sep="\t")

results = []
for gene in GENES:
    if gene not in counts.index or counts.loc[gene].sum() == 0:
        continue
    response = counts.loc[gene].to_numpy(dtype=float)
    exposure = size_factors.loc[counts.columns].to_numpy(dtype=float)
    design = sm.add_constant(metadata[["asthma", "atopy"]].to_numpy(dtype=float), has_constant="add")
    try:
        model = sm.NegativeBinomial(response, design, offset=np.log(exposure), loglike_method="nb2")
        fit = model.fit(disp=0, maxiter=200)
        asthma_coefficient = fit.params[1]
        asthma_p = fit.pvalues[1]
        atopy_coefficient = fit.params[2]
        atopy_p = fit.pvalues[2]
        alpha = fit.params[-1]
        converged = bool(fit.mle_retvals.get("converged", True))
    except Exception as error:
        asthma_coefficient = np.nan
        asthma_p = np.nan
        atopy_coefficient = np.nan
        atopy_p = np.nan
        alpha = np.nan
        converged = False
    group_means = {
        group: float(cpm.loc[gene, metadata.loc[metadata.health_status == group, "sample"]].mean())
        for group in metadata.health_status.unique()
    }
    results.append(
        {
            "gene": gene,
            "total_count": int(response.sum()),
            "asthma_mean_CPM": group_means.get("Atopic asthma", np.nan),
            "atopic_control_mean_CPM": group_means.get("Atopic healthy control", np.nan),
            "nonatopic_control_mean_CPM": group_means.get("Non-atopic healthy control", np.nan),
            "adjusted_asthma_log2_fold_change": float(asthma_coefficient / np.log(2)),
            "adjusted_asthma_NB_p": float(asthma_p),
            "adjusted_atopy_log2_fold_change": float(atopy_coefficient / np.log(2)),
            "adjusted_atopy_NB_p": float(atopy_p),
            "NB_alpha": float(alpha),
            "NB_converged": converged,
        }
    )
results = pd.DataFrame(results)
results["adjusted_asthma_BH_q"] = multipletests(results["adjusted_asthma_NB_p"], method="fdr_bh")[1]
results.to_csv(OUT / "GSE38003_negative_binomial_results.tsv", sep="\t", index=False)

sensitivity = []
for gene in ["ADRB2", "ADRB1", "MYL9", "MYLK"]:
    if gene not in counts.index:
        continue
    for contrast, mask in {
        "asthma_vs_atopic_controls": metadata.health_status.isin(["Atopic asthma", "Atopic healthy control"]),
        "asthma_vs_all_controls": metadata.health_status.isin(["Atopic asthma", "Atopic healthy control", "Non-atopic healthy control"]),
    }.items():
        subset = metadata[mask]
        response = counts.loc[gene, subset["sample"]].to_numpy(dtype=float)
        exposure = size_factors.loc[subset["sample"]].to_numpy(dtype=float)
        asthma_exposure = exposure[subset["asthma"].to_numpy() == 1].sum()
        control_exposure = exposure[subset["asthma"].to_numpy() == 0].sum()
        asthma_count = response[subset["asthma"].to_numpy() == 1].sum()
        control_count = response[subset["asthma"].to_numpy() == 0].sum()
        total_count = int(asthma_count + control_count)
        test_p = 1.0 if total_count == 0 else binomtest(int(asthma_count), total_count, asthma_exposure / (asthma_exposure + control_exposure)).pvalue
        sensitivity.append(
            {
                "gene": gene,
                "contrast": contrast,
                "asthma_count": int(asthma_count),
                "control_count": int(control_count),
                "asthma_exposure": float(asthma_exposure),
                "control_exposure": float(control_exposure),
                "poisson_conditional_p": float(test_p),
            }
        )
pd.DataFrame(sensitivity).to_csv(OUT / "GSE38003_sensitivity.tsv", sep="\t", index=False)

print("Samples:", len(metadata), metadata.health_status.value_counts().to_dict())
print("Library-size factors range:", float(size_factors.min()), float(size_factors.max()))
print("\nSample expression summary:")
print(sample_output[["sample", "health_status", "ADRB2_count", "ADRB2_CPM", "ADRB1_CPM", "MYL9_CPM"]].to_string(index=False))
print("\nNegative-binomial results:")
print(results.to_string(index=False))
print("\nSensitivity:")
print(pd.DataFrame(sensitivity).to_string(index=False))
