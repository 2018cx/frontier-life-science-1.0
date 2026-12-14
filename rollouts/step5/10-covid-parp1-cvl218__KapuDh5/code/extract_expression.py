import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


DATASETS = {
    "lethal_lung": {
        "path": "data/lethal_covid_lung.h5ad",
        "dataset_id": "d8da613f-e681-4c69-b463-e94f5e66847f",
        "dataset_version_id": "1792df55-7cfe-4564-afcf-4bb3ffb73bc0",
        "group_columns": ["donor_id", "cell_type_intermediate"],
    },
    "pbmc_severity": {
        "path": "data/pbmc_who_severity.h5ad",
        "dataset_id": "fa8605cf-f27e-44af-ac2a-476bee4410d3",
        "dataset_version_id": "b6682cd9-7adf-4374-8a23-ea5a9c8eb852",
        "group_columns": ["donor_id", "cell_type"],
    },
    "infection_lung": {
        "path": "data/infection1_lung.h5ad",
        "dataset_id": "2ac76f1b-43ef-4271-8686-2f165570989f",
        "dataset_version_id": "0f476931-bff3-49fc-868f-8885e0a163a6",
        "group_columns": ["virus_strain", "cell_type"],
    },
}

MODULES = {
    "parp1_machinery": ["PARP1", "PARP2", "PARG", "ADPRH", "NAMPT", "SIRT1", "SIRT6"],
    "parthanatos_associated": ["PARP1", "AIFM1", "MIF", "FEN1", "APEX1"],
    "regulated_cell_death": ["RIPK1", "RIPK3", "MLKL", "CASP3", "CASP7", "CASP8", "BAX", "BAK1", "GSDMD", "GSDME", "HMGB1"],
    "antiviral_interferon": ["IFNA1", "IFNB1", "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "RNASEL", "IFI6", "IFI44", "IFI44L", "IRF7", "STAT1"],
    "inflammation": ["TNF", "IL6", "IL1B", "CXCL8", "CXCL10", "CCL2", "CCL3", "CCL4", "NLRP3", "PTGS2", "NFKB1", "RELA", "TNFAIP3"],
    "ifn_gamma": ["IFNG", "IRF1", "STAT1", "CIITA", "GBP1", "GBP2", "GBP5"],
    "nad_metabolism": ["NAMPT", "NAPRT", "NMNAT1", "NMRK1", "CD38", "SIRT1", "SIRT3", "SIRT6"],
    "dna_damage": ["ATM", "ATR", "CHEK1", "CHEK2", "H2AX", "MDC1", "TP53BP1", "PRKDC", "XRCC1", "XRCC5", "XRCC6"],
}

SELECTED_GENES = sorted({gene for genes in MODULES.values() for gene in genes} | {
    "PARP3", "PARP9", "PARP10", "PARP14", "TNKS", "TNKS2", "AIFM2", "FEN1", "ADPRH", "APEX1",
    "PDCD1", "CTLA4", "LAG3", "HAVCR2", "TOX", "MKI67", "TOP2A",
})


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def extract(name, spec, output_dir):
    print(f"Reading {name}: {spec['path']}", flush=True)
    adata = ad.read_h5ad(spec["path"])
    symbols = adata.var["feature_name"].astype(str).to_numpy()
    ensembl_ids = adata.var_names.astype(str).to_numpy()
    symbol_to_index = {}
    for index, symbol in enumerate(symbols):
        symbol_to_index.setdefault(symbol, index)
    selected = [symbol_to_index[gene] for gene in SELECTED_GENES if gene in symbol_to_index]
    selected_symbols = [symbols[index] for index in selected]

    log_expression = adata.X.tocsr()
    selected_log = log_expression[:, selected].toarray().astype(np.float32)
    linear_expression = log_expression
    linear_expression.data = np.expm1(linear_expression.data).astype(np.float32)
    library_sizes = np.asarray(linear_expression.sum(axis=1)).ravel()

    obs = adata.obs.copy()
    obs["cell_index"] = np.arange(adata.n_obs)
    group_values = obs[spec["group_columns"]].fillna("NA").astype(str).agg("|".join, axis=1)
    group_codes, group_names = pd.factorize(group_values, sort=True)
    design = sparse.csr_matrix(
        (np.ones(adata.n_obs, dtype=np.float32), (group_codes, np.arange(adata.n_obs))),
        shape=(len(group_names), adata.n_obs),
    )
    group_sums = (design @ linear_expression).toarray().astype(np.float64)
    totals = group_sums.sum(axis=1)
    cpm = group_sums / totals[:, None] * 1_000_000.0
    logcpm = np.log1p(cpm)

    metadata_rows = []
    for group_code, group_name in enumerate(group_names):
        mask = group_codes == group_code
        row = {"group": group_name, "n_cells": int(mask.sum())}
        for column in spec["group_columns"]:
            values = obs.loc[mask, column].astype(object).fillna("NA").astype(str).unique().tolist()
            row[column] = values[0] if len(values) == 1 else json.dumps(values)
        for column in ["disease", "age", "sex", "who_max", "who_d0", "who_d3", "who_d7", "who_d28", "time_point", "intubation_days", "interval_death_symptoms_onset_days", "pmi_h", "total viral UMIs", "viral takeover"]:
            if column in obs.columns:
                values = obs.loc[mask, column]
                numeric = pd.to_numeric(values, errors="coerce")
                if numeric.notna().any():
                    row[column] = float(numeric.mean())
                else:
                    row[column] = "|".join(sorted(values.astype(object).fillna("NA").astype(str).unique()))
        metadata_rows.append(row)

    output_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output_dir / "selected_cell_log_expression.npz",
        expression=selected_log,
        genes=np.array(selected_symbols),
        cell_index=obs["cell_index"].to_numpy(),
    )
    obs.to_csv(output_dir / "cell_metadata.csv.gz", index=False, compression="gzip")
    np.save(output_dir / "pseudobulk_logcpm.npy", logcpm.astype(np.float32))
    np.save(output_dir / "pseudobulk_cpm.npy", cpm.astype(np.float32))
    np.save(output_dir / "gene_symbols.npy", symbols)
    np.save(output_dir / "ensembl_ids.npy", ensembl_ids)
    pd.DataFrame(metadata_rows).to_csv(output_dir / "pseudobulk_metadata.csv", index=False)
    summary = {
        "dataset": name,
        "dataset_id": spec["dataset_id"],
        "dataset_version_id": spec["dataset_version_id"],
        "source_path": spec["path"],
        "sha256": sha256(spec["path"]),
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "matrix_transform": "log1p(normalized expression); expm1 used before aggregation",
        "reconstructed_library_size_quantiles": np.quantile(library_sizes, [0, 0.25, 0.5, 0.75, 1]).tolist(),
        "group_columns": spec["group_columns"],
        "n_pseudobulk_groups": int(len(group_names)),
        "selected_genes_found": selected_symbols,
        "selected_genes_missing": sorted(set(SELECTED_GENES) - set(selected_symbols)),
        "modules": MODULES,
    }
    (output_dir / "extraction_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({key: summary[key] for key in ["n_cells", "n_genes", "n_pseudobulk_groups", "reconstructed_library_size_quantiles", "selected_genes_missing"]}, indent=2), flush=True)


if __name__ == "__main__":
    root = Path("analysis/intermediate")
    for dataset_name, dataset_spec in DATASETS.items():
        extract(dataset_name, dataset_spec, root / dataset_name)
