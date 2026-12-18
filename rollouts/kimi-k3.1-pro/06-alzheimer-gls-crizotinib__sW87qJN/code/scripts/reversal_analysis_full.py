import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path("/app")
OUT = ROOT / "analysis" / "outputs"
TOP_N = 100
N_PERM = 2000
rng = np.random.default_rng(6140)
effects = pd.read_csv(OUT / "GSE106241_braak_alldiff.csv.gz", index_col=0)
effects["gene"] = effects.gene.astype(str).str.strip()
effects = effects[~effects.gene.isin(["", "nan", "<NA>"])]
disease = effects.groupby("gene").effect.median().dropna()
print("Disease genes", len(disease), "GLS effect", disease.get("GLS"), flush=True)


def score(signature):
    genes = disease.index.intersection(signature.index)
    delta = signature.loc[genes]
    dis = disease.loc[genes]
    assert len(genes) > 5000
    up_set = dis.nlargest(TOP_N).index
    down_set = dis.nsmallest(TOP_N).index
    ranks = delta.rank(pct=True)
    observed = -(ranks.loc[up_set].mean() + (1 - ranks.loc[down_set]).mean()) / 2
    score_matrix = ranks.to_numpy()
    random_scores = np.empty(N_PERM)
    for i in range(N_PERM):
        choices = rng.choice(len(genes), (2, TOP_N), replace=False)
        random_scores[i] = -(score_matrix[choices[0]].mean()
                             + (1 - score_matrix[choices[1]]).mean()) / 2
    return dict(n_genes=len(genes), spearman=stats.spearmanr(dis, delta).statistic,
                reversal_score=observed,
                permutation_p=((random_scores <= observed).sum() + 1) / (N_PERM + 1),
                random_null_mean=random_scores.mean(), random_null_sd=random_scores.std(ddof=1))


records = []


def add_signatures(experiment, frame, metadata, eligible):
    shared = disease.index.intersection(frame.index)
    shared = shared[frame.loc[shared].notna().all(axis=1)]
    frame = frame.loc[shared]
    metadata = metadata.loc[frame.columns]
    scores = {}
    for drug in eligible:
        treatment = metadata.drug.eq(drug)
        control = metadata.drug.eq("DMSO")
        if treatment.sum() < 2:
            continue
        lfc = frame.loc[:, treatment].mean(axis=1) - frame.loc[:, control].mean(axis=1)
        result = score(lfc)
        result.update(experiment=experiment, drug=drug, n_treatment=int(treatment.sum()),
                      n_control=int(control.sum()),
                      concentration_um=metadata.loc[treatment, "concentration (um)"].iloc[0],
                      inference="same_experiment_drug_null", GLS_log2FC=lfc.get("GLS", np.nan))
        records.append(result)
        scores[drug] = lfc
    return pd.DataFrame(scores)


for plate in ["PF003", "FR"]:
    counts = pd.read_csv(ROOT / "data" / "GSE97460" / f"GSE97460_{plate}.cts.txt.gz", sep="\t", index_col=0)
    metadata = pd.read_csv(ROOT / "data" / "GSE97460" / "metadata.tsv", sep="\t")
    if plate == "PF003":
        metadata = metadata[metadata.file.str.startswith("PF003_", na=False)].set_index("title")
        metadata = metadata.reindex(counts.columns)
    else:
        metadata = metadata[metadata.file.str.startswith("FR", na=False)].copy()
        metadata["number"] = metadata.title.str.extract(r"(\d+)").astype(int)[0]
        metadata = metadata.sort_values("number")
        metadata.index = counts.columns
    assert metadata.drug.notna().all()
    logcpm = np.log2((counts + .5) / (counts.sum() + .5) * 1e6)
    logcpm = logcpm[logcpm.mean(axis=1) > 1]
    drugs = sorted(set(metadata.drug) - {"DMSO"})
    add_signatures(plate, logcpm, metadata, drugs)
    print(plate, "shared genes with disease", len(disease.index.intersection(logcpm.index)), flush=True)

with gzip.open(ROOT / "data" / "GPL10558.annot.gz", "rt") as handle:
    for line in handle:
        if line.startswith("ID\t"):
            annotation = pd.read_csv(handle, sep="\t", names=line.rstrip().split("\t"), dtype=str, on_bad_lines="skip")
            break
mapping = annotation.set_index("ID")["Gene symbol"].str.strip()
for series in ["GSE59340", "GSE59342"]:
    frame = pd.read_csv(OUT / f"{series}_crizotinib_times_logFC.csv", index_col=0)
    column = "logFC8h"
    signature = frame[column].copy()
    mapped = pd.Series(signature.index).map(mapping).to_numpy()
    signature = signature[mapped != None]
    signature.index = mapped[mapped != None]
    signature = signature.groupby(level=0).mean().dropna()
    result = score(signature)
    result.update(experiment=series, drug="Crizotinib", n_treatment=3, n_control=2,
                  concentration_um=np.nan, inference="two_controls_nominal",
                  GLS_log2FC=signature.get("GLS", np.nan))
    records.append(result)

for plate in ["U87PS1A", "U87PS1B"]:
    frame = pd.read_csv(OUT / f"{plate}_logCPM_foldchanges.tsv", sep="\t", index_col=0, compression="gzip")
    metadata = pd.read_csv(OUT / f"{plate}_labelled_samples.tsv", sep="\t").set_index("Unnamed: 0")
    metadata = metadata.loc[frame.columns]
    frame = frame.loc[:, ~metadata.drug.isin(["DMSO", "UNTREATED"])]
    frame = frame.loc[frame.notna().all(axis=1)]
    for sample in frame:
        result = score(frame[sample])
        result.update(experiment=plate, drug=metadata.loc[sample, "drug"], sample=sample,
                      n_treatment=1, n_control=2, concentration_um=metadata.loc[sample, "concentration (um)"],
                      inference="single_well_exploratory", GLS_log2FC=frame.loc["GLS", sample])
        records.append(result)
    print(plate, "single wells", frame.shape[1], flush=True)

results = pd.DataFrame(records)
results["negative_rho"] = -results.spearman
for (experiment, inference), idx in results.groupby(["experiment", "inference"]).groups.items():
    subset = results.loc[idx]
    for metric in ["reversal_score", "negative_rho"]:
        rank = subset[metric].rank()
        results.loc[idx, metric + "_drug_percentile"] = rank / len(subset)
        results.loc[idx, metric + "_rank"] = rank
    hit = subset.drug.astype(str).str.strip().str.lower().eq("crizotinib")
    if hit.any():
        value = subset.loc[hit, "reversal_score"].iloc[0]
        results.loc[hit[hit].index, "same_drug_null_p"] = ((subset.reversal_score <= value).sum() + 1) / (len(subset) + 1)
core = results.experiment.eq("PF003")
results.loc[core, "BH_q_within_drug_null"] = multipletests(results.loc[core, "permutation_p"], method="fdr_bh")[1]
results.to_csv(OUT / "reversal_scores.tsv", sep="\t", index=False)
print(results[results.drug.eq("Crizotinib")].to_string(index=False), flush=True)
