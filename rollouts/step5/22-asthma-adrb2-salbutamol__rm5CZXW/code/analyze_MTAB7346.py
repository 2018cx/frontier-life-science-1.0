import json
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import mannwhitneyu, ttest_ind


DATA = Path("/app/data")
OUT = Path("/app/analysis/results")
GENES = {
    "ADRB2": 154,
    "ADRB1": 153,
    "GNAS": 2778,
    "ADCY2": 108,
    "PRKACA": 5550,
    "PRKACB": 5567,
    "CREB1": 1388,
    "MYLK": 8538,
    "MYL9": 10399,
    "ACTA2": 59,
    "TAGLN": 6872,
    "MYH11": 4629,
    "CNN1": 1266,
    "CALD1": 800,
    "DES": 1674,
}
connection = sqlite3.connect(DATA / "hgu133plus2.db/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite")
probe_to_gene = {
    gene: [row[0] for row in connection.execute("select probe_id from probes where gene_id=? and is_multiple=0", (str(entrez),))]
    for gene, entrez in GENES.items()
}

sdrf = pd.read_csv(DATA / "E-MTAB-7346.sdrf.txt", sep="\t")
metadata = pd.DataFrame(
    {
        "sample": sdrf["Derived Array Data File"].str.replace("_Metrics.txt", "", regex=False),
        "disease": sdrf["Characteristics[disease]"],
        "individual": sdrf["Characteristics[individual]"],
        "age": pd.to_numeric(sdrf["Characteristics[age]"]),
        "sex": sdrf["Characteristics[sex]"],
        "clinical_history": sdrf["Characteristics[clinical history]"],
    }
)
metadata["asthma"] = (metadata["disease"] == "asthma").astype(int)
metadata["male"] = (metadata["sex"] == "male").astype(int)

matrices = []
detection_rows = []
for sample in metadata["sample"]:
    table = pd.read_csv(DATA / "E-MTAB-7346" / f"{sample}_Metrics.txt", sep="\t", skiprows=2)
    table = table.rename(columns={"Probe Set Name": "probe_id", "Signal": sample})
    matrices.append(table.set_index("probe_id")[sample])
    detection = table[["probe_id", "Detection p-value"]].copy()
    detection["sample"] = sample
    detection_rows.append(detection)
signal = pd.concat(matrices, axis=1)
detection = pd.concat(detection_rows, ignore_index=True)

sample_output = metadata.copy()
results = []
for gene, probes in probe_to_gene.items():
    available = [probe for probe in probes if probe in signal.index]
    if not available:
        continue
    gene_signal = signal.loc[available].T
    gene_detection = detection[detection["probe_id"].isin(available)].pivot(index="sample", columns="probe_id", values="Detection p-value").reindex(metadata["sample"])
    for probe in available:
        sample_output[f"{probe}_log2_signal"] = sample_output["sample"].map(np.log2(gene_signal[probe].clip(lower=1)))
        sample_output[f"{probe}_detection_p"] = sample_output["sample"].map(gene_detection[probe])
    asthma_values = gene_signal.loc[metadata.loc[metadata.asthma == 1, "sample"], available].to_numpy().ravel()
    control_values = gene_signal.loc[metadata.loc[metadata.asthma == 0, "sample"], available].to_numpy().ravel()
    welch = ttest_ind(np.log2(asthma_values), np.log2(control_values), equal_var=False)
    mann = mannwhitneyu(np.log2(asthma_values), np.log2(control_values), alternative="two-sided")
    adjusted_tests = []
    for probe in available:
        response = np.log2(gene_signal.loc[metadata["sample"], probe].clip(lower=1).to_numpy())
        design = sm.add_constant(metadata[["asthma", "age", "male"]].to_numpy(dtype=float), has_constant="add")
        fit = sm.OLS(response, design).fit()
        adjusted_tests.append(
            {
                "probe_id": probe,
                "asthma_log2_fold_change_adjusted": float(fit.params[1]),
                "asthma_p_adjusted": float(fit.pvalues[1]),
                "asthma_p_unadjusted": float(fit.pvalues[1]),
            }
        )
    results.append(
        {
            "gene": gene,
            "probe_ids": ";".join(available),
            "n_probes": len(available),
            "asthma_geometric_mean_signal": float(np.exp(np.log(asthma_values).mean())),
            "control_geometric_mean_signal": float(np.exp(np.log(control_values).mean())),
            "asthma_log2_fold_change": float(np.log2(asthma_values).mean() - np.log2(control_values).mean()),
            "welch_log2_p": float(welch.pvalue),
            "mann_whitney_log2_p": float(mann.pvalue),
            "adjusted_probe_results": adjusted_tests,
            "maximum_detection_p": float(gene_detection.to_numpy().max()),
        }
    )
sample_output.to_csv(OUT / "MTAB7346_sample_expression.tsv", sep="\t", index=False)
(OUT / "MTAB7346_results.json").write_text(json.dumps(results, indent=2))
summary = pd.DataFrame([{key: value for key, value in row.items() if key != "adjusted_probe_results"} for row in results])
summary.to_csv(OUT / "MTAB7346_summary.tsv", sep="\t", index=False)
print("Samples:", metadata.disease.value_counts().to_dict())
print("ADRB2 probes:", probe_to_gene["ADRB2"])
print(summary.to_string(index=False))
print("\nADRB2 per-sample:")
columns = ["sample", "disease", "age", "sex"] + [f"{probe}_log2_signal" for probe in probe_to_gene["ADRB2"]] + [f"{probe}_detection_p" for probe in probe_to_gene["ADRB2"]]
print(sample_output[columns].to_string(index=False))
print("\nAdjusted probe-level results:")
for row in results:
    if row["gene"] in ["ADRB2", "ADRB1"]:
        print(row["gene"], row["adjusted_probe_results"])
