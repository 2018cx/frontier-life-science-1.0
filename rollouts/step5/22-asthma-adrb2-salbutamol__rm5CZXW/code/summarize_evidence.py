import json
import math
from pathlib import Path

import pandas as pd


OUT = Path("/app/analysis/results")
structures = pd.read_csv(OUT / "structure_summary.tsv", sep="\t")
contacts = pd.read_csv(OUT / "ligand_receptor_contacts.tsv", sep="\t")
interfaces = pd.read_csv(OUT / "Gs_interface_contacts.tsv", sep="\t")
conformations = pd.read_csv(OUT / "receptor_conformation_comparisons.tsv", sep="\t")
mtab = pd.read_csv(OUT / "MTAB7346_summary.tsv", sep="\t")
mtab_details = json.loads((OUT / "MTAB7346_results.json").read_text())
gse38003 = pd.read_csv(OUT / "GSE38003_negative_binomial_results.tsv", sep="\t")
gse52778 = pd.read_csv(OUT / "GSE52778_quasipoisson_results.tsv", sep="\t")
gse52778_samples = pd.read_csv(OUT / "GSE52778_sample_expression.tsv", sep="\t")
pair_verification = json.loads((OUT / "read_pair_verification.json").read_text())
identity = json.loads((OUT / "structure_analysis.json").read_text())

summary = {
    "structures": {
        "human_ADRB2_ADRB1_sequence_identity": identity["human_ADRB2_ADRB1_sequence_identity"],
        "salbutamol_ADRB2": structures[structures.pdb_id == "7DHI"].to_dict(orient="records")[0],
        "salbutamol_ADRB1": structures[structures.pdb_id == "6H7M"].to_dict(orient="records")[0],
        "salbutamol_ADRB2_contacts": contacts[contacts.pdb_id == "7DHI"].to_dict(orient="records"),
        "salbutamol_ADRB1_contacts": contacts[contacts.pdb_id == "6H7M"].to_dict(orient="records"),
        "Gs_interfaces": interfaces.to_dict(orient="records"),
        "conformations": conformations.to_dict(orient="records"),
    },
    "disease_target": {
        "MTAB7346_ADRB2": mtab[mtab.gene == "ADRB2"].to_dict(orient="records")[0],
        "MTAB7346_ADRB2_adjusted": next(row["adjusted_probe_results"] for row in mtab_details if row["gene"] == "ADRB2"),
        "GSE38003_ADRB2": gse38003[gse38003.gene == "ADRB2"].to_dict(orient="records")[0],
        "GSE38003_ADRB2_sensitivity": pd.read_csv(OUT / "GSE38003_sensitivity.tsv", sep="\t").query("gene == 'ADRB2'").to_dict(orient="records"),
    },
    "drug_perturbation": {
        "samples": len(gse52778_samples),
        "all_read_pairs_name_verified": all(row["qnames_match"] for row in pair_verification),
        "mapping_rate_min": float(gse52778_samples.mapping_rate.min()),
        "mapping_rate_max": float(gse52778_samples.mapping_rate.max()),
        "ADRB2_total_count": float(gse52778_samples.ADRB2_count.sum()),
        "ADRB1_total_count": float(gse52778_samples.ADRB1_count.sum()),
        "ADRB2_TPM_min": float(gse52778_samples.ADRB2_TPM.min()),
        "ADRB2_TPM_max": float(gse52778_samples.ADRB2_TPM.max()),
        "tested_primary_protein_coding_genes": len(gse52778),
        "albuterol_BH_q_lt_0_05": int((gse52778.albuterol_BH_q < 0.05).sum()),
        "albuterol_BH_q_lt_0_10": int((gse52778.albuterol_BH_q < 0.10).sum()),
        "top_albuterol": gse52778.sort_values("albuterol_p").head(10).to_dict(orient="records"),
        "key_genes": pd.read_csv(OUT / "GSE52778_key_gene_results.tsv", sep="\t").to_dict(orient="records"),
    },
}
def clean(value):
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, list):
        return [clean(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value

summary = clean(summary)
(OUT / "evidence_summary.json").write_text(json.dumps(summary, indent=2, default=float, allow_nan=False))
print(json.dumps(summary, indent=2, default=float, allow_nan=False))
