import logging
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import ttest_ind

logging.getLogger("pydeseq2").setLevel(logging.WARNING)
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw"
OUT = ROOT / "analysis/tables"
GENE_SETS = {
    "PAR_turnover": ["PARP1", "PARP2", "PARP3", "PARG", "NUDT16"],
    "inflammation": ["IL6", "TNF", "IL1B", "CXCL8", "CCL2", "CCL3", "CXCL10", "NFKB1", "RELA"],
    "innate": ["IFNB1", "IFNL1", "IRF3", "IRF7", "STAT1", "STAT2", "ISG15", "MX1", "OAS1", "IFIH1", "DDX58"],
    "cell_death": ["CASP3", "CASP7", "FAS", "FADD", "BAX", "BAK1", "MLKL", "RIPK1", "RIPK3"],
    "autophagy_hypothesis": ["ATG5", "ATG7", "BECN1", "MAP1LC3B"],
    "DNA_repair": ["XRCC1", "APEX1", "LIG3", "POLB", "XPC"],
}


def gene_score(log_counts, genes):
    selected = log_counts.loc[[gene for gene in genes if gene in log_counts.index]]
    return selected.sub(selected.mean(axis=1), axis=0).div(selected.std(axis=1), axis=0).mean(axis=0)


def fit(counts, metadata, contrast, output_name):
    keep = (counts > 0).sum(axis=0) >= 2
    dataset = DeseqDataSet(
        counts=counts.loc[:, keep], metadata=metadata, design_factors=contrast[0],
        refit_cooks=False, quiet=True,
    )
    dataset.deseq2()
    factor, alternative, reference = contrast
    contrast_column = f"{factor}_{alternative}_vs_{reference}"
    assert contrast_column in dataset.obsm["design_matrix"].columns
    numeric_contrast = dataset.obsm["design_matrix"].columns.get_loc(contrast_column)
    stats = DeseqStats(dataset, quiet=True)
    assert np.allclose(stats.contrast_vector, np.eye(len(stats.contrast_vector))[numeric_contrast])
    print("DESIGN_MATRIX_COLUMNS", dataset.obsm["design_matrix"].columns.tolist(), flush=True)
    print("CONTRAST_VECTOR", stats.contrast_vector.tolist(), flush=True)
    stats.summary()
    results = stats.results_df
    results.to_csv(OUT / output_name, sep="\t")
    normalized = pd.DataFrame(
        dataset.layers["normed_counts"], index=metadata.index, columns=counts.columns[keep]
    ).T
    return results, normalized


raw = pd.read_csv(RAW / "GSE147507_RawReadCounts_Human.tsv.gz", sep="\t", index_col=0)
metadata = pd.DataFrame({"title": raw.columns}, index=raw.columns)
metadata["cell"] = metadata.title.str.extract(
    r"Series\d+_(NHBE|A549-ACE2|A549|Calu3)", expand=False
).fillna("biopsy")
metadata["condition"] = np.select(
    [metadata.title.str.contains("Mock"), metadata.title.str.contains("SARS-CoV-2")],
    ["Mock", "SARS2"], default="Other",
)
metadata.loc[metadata.title.str.contains("HealthyLung"), ["cell", "condition"]] = ["biopsy", "Healthy"]
metadata.loc[metadata.title.str.contains("COVID19Lung"), "condition"] = "COVID"
metadata["batch"] = metadata.title.str.extract(r"(Series\d+)", expand=False)
metadata.to_csv(OUT / "infection_metadata.tsv", sep="\t")

use = (
    metadata.cell.isin(["NHBE", "Calu3", "A549-ACE2"])
    & metadata.condition.isin(["SARS2", "Mock"])
    & ~metadata.title.str.contains("_Rux_")
)
epithelial_metadata = metadata.loc[use]
epithelial_counts = raw.loc[:, use].T.astype(int)
differential, normalized = fit(
    epithelial_counts, epithelial_metadata, ["condition", "SARS2", "Mock"],
    "infection_epithelial_deseq2.tsv",
)
genes = ["PARP1", "PARP2", "PARG", "PARP10", "PARP14", "IL6", "TNF", "CASP3", "BAX"]
print("EPITHELIAL_INPUT_DIMENSIONS", raw.shape, flush=True)
print("EPITHELIAL_DESIGN ~ cell + condition; unpaired; n", len(epithelial_metadata), flush=True)
print(epithelial_metadata.groupby(["cell", "condition"]).size().to_string(), flush=True)
print("COMBINED_EPITHELIAL_CELL_TYPE_ADJUSTED", differential.loc[genes].to_string(), flush=True)

log_normalized = np.log2(normalized + 1)
scores = pd.DataFrame({name: gene_score(log_normalized, genes_in_set) for name, genes_in_set in GENE_SETS.items()})
scores["PARP1"] = log_normalized.loc["PARP1"]
scores = epithelial_metadata.join(scores)
scores.to_csv(OUT / "infection_epithelial_scores.tsv", sep="\t")
results = []
for cell, group in scores.groupby("cell"):
    for readout in ["PARP1", *GENE_SETS]:
        mock = group.loc[group.condition == "Mock", readout]
        infected = group.loc[group.condition == "SARS2", readout]
        test = ttest_ind(infected, mock, equal_var=False)
        results.append({
            "cell": cell, "readout": readout, "n_mock": len(mock), "n_infected": len(infected),
            "mock_mean": mock.mean(), "infected_mean": infected.mean(),
            "infected_minus_mock": infected.mean() - mock.mean(),
            "welch_p_unadjusted": test.pvalue,
            "PARP1_inflammation_spearman": group.PARP1.corr(group.inflammation, method="spearman"),
        })
welch = pd.DataFrame(results)
welch.to_csv(OUT / "infection_epithelial_scores_test.tsv", sep="\t", index=False)
print(
    "STRATIFIED_WELCH_SECONDARY_NOT_MODEL_PVALUES",
    welch.loc[welch.readout == "PARP1"].to_string(index=False), flush=True,
)

biopsy = metadata.condition.isin(["Healthy", "COVID"])
metadata.loc[biopsy].to_csv(OUT / "infection_lung_biopsy_metadata.tsv", sep="\t")
print("LUNG_BIOPSY_DESCRIPTIVE_ONLY", flush=True)
print(metadata.loc[biopsy].groupby("condition").size().to_string(), flush=True)
print("No biopsy NB differential fit: four unmatched samples cannot support inference.", flush=True)
