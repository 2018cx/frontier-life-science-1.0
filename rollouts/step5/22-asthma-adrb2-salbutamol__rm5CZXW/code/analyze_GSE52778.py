import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


DATA = Path("/app/data")
ANALYSIS = Path("/app/analysis")
OUT = ANALYSIS / "results"
OUT.mkdir(parents=True, exist_ok=True)

sdrf = pd.read_csv(DATA / "E-GEOD-52778.sdrf.txt", sep="\t")
metadata_rows = []
quant_rows = []
tpm_rows = []
mapping_rows = []
for (run, cell_line, treatment), group in sdrf.groupby(["Comment [ENA_RUN]", "Characteristics [cell line]", "FactorValue [treatment]"]):
    metadata_rows.append({"run": run, "cell_line": cell_line, "treatment": treatment})
    quant_path = ANALYSIS / "salmon_quant" / run / "quant.genes.sf"
    quant = pd.read_csv(quant_path, sep="\t")
    quant["gene_id"] = quant["Name"].str.replace(r"\.\d+$", "", regex=True)
    quant = quant.groupby("gene_id", as_index=False).agg({"NumReads": "sum", "TPM": "sum"})
    quant_rows.append(quant.set_index("gene_id")["NumReads"].rename(run))
    tpm_rows.append(quant.set_index("gene_id")["TPM"].rename(run))
    log_text = (ANALYSIS / "results" / f"salmon_{run}.log").read_text()
    matches = re.findall(r"mapped (\d+) / (\d+) fragments", log_text)
    num_mapped, num_processed = map(int, matches[-1]) if matches else (0, 0)
    mapping_rows.append(
        {
            "run": run,
            "cell_line": cell_line,
            "treatment": treatment,
            "mapping_rate": num_mapped / num_processed if num_processed else np.nan,
            "num_processed": num_processed,
            "num_mapped": num_mapped,
            "library_types": "IU",
        }
    )
metadata = pd.DataFrame(metadata_rows)
counts = pd.concat(quant_rows, axis=1).fillna(0)
counts.index.name = "gene_id"
symbols = pd.read_csv(ANALYSIS / "ensembl_gene_symbols.tsv", sep="\t", names=["gene_id", "symbol"])
biotypes = pd.read_csv(ANALYSIS / "ensembl_gene_biotypes.tsv", sep="\t", names=["gene_id", "gene_biotype"])
regions = pd.read_csv(ANALYSIS / "ensembl_gene_regions.tsv", sep="\t", names=["gene_id", "region_type", "region_name"])
tpm = pd.concat(tpm_rows, axis=1).fillna(0)
tpm.index.name = "gene_id"
counts = counts.join(symbols.set_index("gene_id"), how="left").join(biotypes.set_index("gene_id"), how="left").join(regions.set_index("gene_id"), how="left")
counts["symbol"] = counts["symbol"].fillna(pd.Series(counts.index, index=counts.index))

positive_genes = counts[(counts.iloc[:, :16] > 0).all(axis=1)]
geometric_means = np.exp(np.log(positive_genes.iloc[:, :16].clip(lower=0.1)).mean(axis=1))
size_factors = positive_genes.iloc[:, :16].div(geometric_means, axis=0).median(axis=0)
size_factors = size_factors / np.exp(np.log(size_factors).mean())
normalized = counts.iloc[:, :16].div(size_factors, axis=1)
cpm = normalized.div(normalized.sum(axis=0), axis=1) * 1e6

design = pd.DataFrame({"intercept": 1.0}, index=metadata.index)
for donor in sorted(metadata.cell_line.unique())[1:]:
    design[f"donor_{donor}"] = (metadata.cell_line == donor).astype(float)
for treatment in ["albuterol", "dexamethasone", "albuterol and dexamethasone"]:
    design[f"treatment_{treatment}"] = (metadata.treatment == treatment).astype(float)

contrasts = {}
for treatment in ["albuterol", "dexamethasone", "albuterol and dexamethasone"]:
    vector = np.zeros(design.shape[1])
    vector[design.columns.get_loc(f"treatment_{treatment}")] = 1
    contrasts[treatment] = vector
vector = np.zeros(design.shape[1])
vector[design.columns.get_loc("treatment_albuterol and dexamethasone")] = 1
vector[design.columns.get_loc("treatment_dexamethasone")] = -1
contrasts["albuterol_with_dex"] = vector
vector = np.zeros(design.shape[1])
vector[design.columns.get_loc("treatment_albuterol and dexamethasone")] = 1
vector[design.columns.get_loc("treatment_albuterol")] = -1
vector[design.columns.get_loc("treatment_dexamethasone")] = -1
contrasts["interaction"] = vector

results = []
for gene_id, row in counts.iterrows():
    response = row.iloc[:16].to_numpy(dtype=float)
    primary_chromosome = row["region_type"] == "chromosome" and str(row["region_name"]) in {str(number) for number in range(1, 23)} | {"X", "Y", "MT"}
    if row["gene_biotype"] != "protein_coding" or not primary_chromosome or response.sum() < 20 or (response > 0).sum() < 4:
        continue
    try:
        fit = sm.GLM(response, design.to_numpy(dtype=float), family=sm.families.Poisson(), offset=np.log(size_factors.to_numpy())).fit(scale="X2", maxiter=100)
        record = {
            "gene_id": gene_id,
            "symbol": row["symbol"],
            "gene_biotype": row["gene_biotype"],
            "region_type": row["region_type"],
            "region_name": row["region_name"],
            "total_count": float(response.sum()),
            "mean_CPM": float(cpm.loc[gene_id].mean()),
        }
        for treatment, vector in contrasts.items():
            test = fit.wald_test(vector, use_f=True, scalar=True)
            record[f"{treatment}_log2_fold_change"] = float((vector @ fit.params) / np.log(2))
            record[f"{treatment}_F"] = float(np.asarray(test.statistic).squeeze())
            record[f"{treatment}_p"] = float(np.asarray(test.pvalue).squeeze())
        record["quasi_poisson_dispersion"] = float(fit.pearson_chi2 / fit.df_resid)
        record["converged"] = bool(fit.converged)
        results.append(record)
    except Exception:
        continue
results = pd.DataFrame(results)
for treatment in contrasts:
    results[f"{treatment}_BH_q"] = multipletests(results[f"{treatment}_p"], method="fdr_bh")[1]
results.to_csv(OUT / "GSE52778_quasipoisson_results.tsv", sep="\t", index=False)

sample_expression = metadata.copy()
sample_expression["size_factor"] = sample_expression["run"].map(size_factors)
sample_expression["mapping_rate"] = sample_expression["run"].map(pd.DataFrame(mapping_rows).set_index("run")["mapping_rate"])
for gene in ["ADRB2", "ADRB1", "GNAS", "ADCY2", "CREB1", "FOS", "EGR1", "NR4A1", "DUSP1", "PDE4D", "ACTA2", "TAGLN", "MYL9"]:
    matching = counts.index[counts["symbol"] == gene]
    if len(matching):
        gene_id = matching[0]
        sample_expression[f"{gene}_count"] = sample_expression["run"].map(counts.loc[gene_id].iloc[:16])
        sample_expression[f"{gene}_TPM"] = sample_expression["run"].map(tpm.loc[gene_id])
        sample_expression[f"{gene}_CPM"] = sample_expression["run"].map(cpm.loc[gene_id])
sample_expression.to_csv(OUT / "GSE52778_sample_expression.tsv", sep="\t", index=False)
pd.DataFrame(mapping_rows).to_csv(OUT / "GSE52778_mapping.tsv", sep="\t", index=False)
counts.to_csv(OUT / "GSE52778_gene_counts.tsv", sep="\t")
cpm.to_csv(OUT / "GSE52778_CPM.tsv", sep="\t")
tpm.to_csv(OUT / "GSE52778_TPM.tsv", sep="\t")

key_genes = ["ADRB2", "ADRB1", "GNAS", "ADCY2", "CREB1", "FOS", "EGR1", "NR4A1", "DUSP1", "PDE4D", "ACTA2", "TAGLN", "MYL9"]
key_results = results[results["symbol"].isin(key_genes)].copy()
key_results.to_csv(OUT / "GSE52778_key_gene_results.tsv", sep="\t", index=False)
for treatment in contrasts:
    top = results.sort_values(f"{treatment}_p").head(30)
    top.to_csv(OUT / f"GSE52778_top_{treatment.replace(' ', '_')}.tsv", sep="\t", index=False)

print("Tested primary-chromosome protein-coding genes:", len(results))
print("Mapping summary:")
print(pd.DataFrame(mapping_rows).to_string(index=False))
print("\nSize-factor range:", float(size_factors.min()), float(size_factors.max()))
print("\nKey sample expression:")
print(sample_expression[["run", "cell_line", "treatment", "ADRB2_count", "ADRB2_TPM", "ADRB1_count", "ADRB1_TPM", "FOS_count", "EGR1_count", "DUSP1_count", "PDE4D_count"]].to_string(index=False))
print("\nKey gene results:")
columns = ["symbol", "total_count", "mean_CPM", "albuterol_log2_fold_change", "albuterol_p", "albuterol_BH_q", "albuterol_with_dex_log2_fold_change", "albuterol_with_dex_p", "dexamethasone_log2_fold_change", "dexamethasone_p", "quasi_poisson_dispersion"]
print(key_results[columns].sort_values("albuterol_p").to_string(index=False))
for treatment in contrasts:
    print(f"\nTop {treatment} results:")
    print(results.sort_values(f"{treatment}_p")[["symbol", f"{treatment}_log2_fold_change", f"{treatment}_p", f"{treatment}_BH_q"]].head(15).to_string(index=False))
