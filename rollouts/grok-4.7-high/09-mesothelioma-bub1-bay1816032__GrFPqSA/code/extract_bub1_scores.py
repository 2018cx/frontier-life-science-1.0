#!/usr/bin/env python3
"""Extract checkpoint-gene fitness scores for mesothelioma and comparator models."""
import zipfile
import pandas as pd
import numpy as np
from pathlib import Path

ZIP = Path("/app/data/raw/sanger/Project_Score2.zip")
SCALED = "Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_scaled_bayesian_factors_20250624.tsv"
BF = "Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_bayesian_factors_20250624.tsv"
FC = "Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv"
BIN = "Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_binary_matrix_20250624.tsv"
OUT = Path("/app/analysis/tables")
OUT.mkdir(parents=True, exist_ok=True)

# Genes: BUB1 itself, paralog, core SAC, other mitotic kinases, and essential controls
GENES = {
    "BUB1", "BUB1B", "BUB3", "MAD1L1", "MAD2L1", "CDC20", "TTK", "AURKB", "PLK1",
    "BIRC5", "CENPE", "ZW10", "KNTC1", "TRIP13", "ESPL1", "PTTG1", "CDC27",
    "AURKA", "CDK1", "WEE1", "CHEK1", "RPS14", "PCNA", "POLR2A", "KIF11",
    "TP53", "NF2", "BAP1", "CDKN2A",
}

def load_meta():
    z = zipfile.ZipFile(ZIP)
    with z.open(SCALED) as f:
        names = f.readline().decode().rstrip("\n").split("\t")
        ids = f.readline().decode().rstrip("\n").split("\t")
        src = f.readline().decode().rstrip("\n").split("\t")
        qc = f.readline().decode().rstrip("\n").split("\t")
        genehdr = f.readline().decode().rstrip("\n").split("\t")
    assert genehdr[0] == "gene_id" and genehdr[1] == "symbol"
    meta = pd.DataFrame({
        "col": np.arange(len(names)),
        "model_name": names,
        "model_id": ids,
        "source": src,
        "qc_pass": qc,
    })
    # drop annotation columns
    meta = meta.iloc[3:].copy()
    meta["qc_pass"] = meta["qc_pass"].astype(str).str.upper().eq("TRUE")
    return meta

def extract(filename, meta, wanted_cols):
    z = zipfile.ZipFile(ZIP)
    rows = []
    with z.open(filename) as f:
        for _ in range(5):
            f.readline()
        for line in f:
            parts = line.decode().rstrip("\n").split("\t")
            symbol = parts[1]
            if symbol not in GENES:
                continue
            rec = {"symbol": symbol, "gene_id": parts[0], "ensembl": parts[2]}
            for c in wanted_cols:
                val = parts[c] if c < len(parts) else ""
                rec[c] = val
            rows.append(rec)
    df = pd.DataFrame(rows)
    return df

def main():
    meta = load_meta()
    models = pd.read_csv("/app/data/raw/sanger/model_list.csv.gz")
    meso_ids = set(models.loc[models.cancer_type.eq("Mesothelioma"), "model_id"])
    meta["is_meso"] = meta.model_id.isin(meso_ids)
    # join cancer type
    meta = meta.merge(
        models[["model_id", "cancer_type", "cancer_type_detail", "tissue", "ploidy", "model_type"]],
        on="model_id", how="left",
    )
    print("screen columns", len(meta), "qc", int(meta.qc_pass.sum()), "meso cols", int(meta.is_meso.sum()))
    print(meta.loc[meta.is_meso, ["model_name", "model_id", "source", "qc_pass", "cancer_type_detail", "ploidy"]].to_string(index=False))
    meta.to_csv(OUT / "score_column_metadata.csv", index=False)

    wanted = meta.loc[meta.qc_pass, "col"].astype(int).tolist()
    # also keep non-qc for transparency but primary analysis uses qc_pass
    for label, fn in [("scaled_bf", SCALED), ("bf", BF), ("fc", FC), ("binary", BIN)]:
        print("extract", label)
        df = extract(fn, meta, wanted)
        # melt
        long = df.melt(id_vars=["symbol", "gene_id", "ensembl"], var_name="col", value_name="value")
        long["col"] = long["col"].astype(int)
        long = long.merge(meta, on="col", how="left")
        long["value"] = pd.to_numeric(long["value"], errors="coerce")
        long.to_csv(OUT / f"checkpoint_scores_{label}.csv", index=False)
        print(label, long.shape, "symbols", sorted(long.symbol.unique()))

if __name__ == "__main__":
    main()
