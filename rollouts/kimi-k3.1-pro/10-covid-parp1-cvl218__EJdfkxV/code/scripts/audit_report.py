import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "analysis/tables"


def equal(actual, expected, tolerance=0.00051):
    if abs(actual - expected) > tolerance:
        raise AssertionError((actual, expected))


infection = pd.read_csv(TABLE / "infection_epithelial_deseq2.tsv", sep="\t", index_col=0)
expected_infection = {
    "PARP1": (-0.524, 0.142), "PARP2": (0.227, 0.614), "PARG": (-0.192, 0.314),
    "PARP10": (2.150, 0.0159), "PARP14": (2.148, 0.000000454),
    "IL6": (5.332, 0.000000000348), "TNF": (5.172, 0.0000000000000215),
    "CASP3": (-0.318, 0.362), "BAX": (0.036, 0.967),
}
for gene, (fold_change, qvalue) in expected_infection.items():
    equal(infection.loc[gene, "log2FoldChange"], fold_change)
    equal(infection.loc[gene, "padj"], qvalue, tolerance=max(qvalue * 0.006, 1e-14))
cell_counts = pd.read_csv(TABLE / "infection_metadata.tsv", sep="\t", index_col=0)
use = cell_counts.cell.isin(["NHBE", "Calu3", "A549-ACE2"]) & cell_counts.condition.isin(["SARS2", "Mock"])
use &= ~cell_counts.title.str.contains("_Rux_")
assert use.sum() == 28
strata = pd.read_csv(TABLE / "infection_epithelial_scores_test.tsv", sep="\t").query("readout == 'PARP1'").set_index("cell")
for cell, difference, pvalue, mock_n, infected_n in [
    ("A549-ACE2", -0.957, 0.00000861, 6, 6), ("Calu3", -1.001, 0.00274, 3, 3), ("NHBE", 0.386, 0.0446, 7, 3)
]:
    equal(strata.loc[cell, "infected_minus_mock"], difference, 0.001)
    equal(strata.loc[cell, "welch_p_unadjusted"], pvalue, max(pvalue * 0.001, 0.00001))
    assert strata.loc[cell, ["n_mock", "n_infected"]].tolist() == [mock_n, infected_n]

blood = pd.read_csv(TABLE / "blood_deseq2_all_genes.tsv", sep="\t", index_col=0)
equal(blood.loc["PARP1", "ICU_log2FC"], -0.3189, 0.0001)
equal(blood.loc["PARP1", "q_all_expressed"], 0.00293, 0.00001)
equal(blood.loc["PARP14", "ICU_log2FC"], -0.661, 0.001)
severity = pd.read_csv(TABLE / "blood_case_severity_models.tsv", sep="\t", index_col=0)
equal(severity.loc["PARP1_log2TPM", "mean_ICU"], 3.836, 0.001)
equal(severity.loc["PARP1_log2TPM", "mean_nonICU"], 4.700, 0.001)
equal(severity.loc["PARP1_log2TPM", "adj_difference_ICU_minus_nonICU"], -0.815, 0.001)
assert int(severity.loc["PARP1_log2TPM", "n_ICU"]) == 50
assert int(severity.loc["PARP1_log2TPM", "n_nonICU"]) == 50
pathway = pd.read_csv(TABLE / "blood_pathway_associations.tsv", sep="\t").set_index(["target_expr", "pathway_score"])
for score, rho, coefficient, pvalue in [("inflammation", 0.634, 0.367, 0.0000324), ("cell_death", 0.506, 0.280, 0.000551), ("innate", 0.369, 0.251, 0.0696)]:
    r = pathway.loc[("PARP1_log2TPM", score)]
    equal(r.marginal_rho, rho, 0.001)
    equal(r.conditional_coef, coefficient, 0.001)
    equal(r.conditional_p, pvalue, max(pvalue * 0.005, 0.0000001))
    assert int(r.n) == 98
labs = pd.read_csv(TABLE / "blood_lab_associations.tsv", sep="\t").set_index(["lab", "gene"])
for lab, rho, pvalue, conditional_p in [("crp_value", -0.261, 0.0128, 0.263), ("ferritin_value", -0.296, 0.00419, 0.107)]:
    r = labs.loc[(lab, "PARP1_log2TPM")]
    equal(r.rho, rho, 0.001)
    equal(r.spearman_p, pvalue, 0.00005)
    equal(r.conditional_p, conditional_p, 0.001)
disease = pd.read_csv(TABLE / "blood_disease_icu_separate.tsv", sep="\t").set_index(["outcome", "structure_coeff"])
equal(disease.loc[("PARP1_log2TPM", "COVID"), "coef"], 0.738, 0.001)
equal(disease.loc[("PARP1_log2TPM", "COVID"), "p"], 0.000171, 0.000001)
scores = pd.read_csv(TABLE / "blood_sample_scores.tsv", sep="\t")
for case, icu, column, median_value in [(True, False, "crp_value", 114), (True, True, "crp_value", 147.3), (True, False, "ferritin_value", 563), (True, True, "ferritin_value", 741)]:
    equal(scores.loc[(scores.case == case) & (scores.icu == int(icu)), column].median(), median_value, 0.1)

balf = pd.read_csv(TABLE / "BALF_mild_healthy_pseudobulk.tsv", sep="\t").set_index("gene")
for gene, healthy, mild, ratio, pvalue in [("PARP1", 0.267, 0.420, 0.165, 0.1), ("PARP14", 0.671, 3.18, 1.32, 0.1), ("CXCL10", 0.415, 48.37, 5.12, 0.1), ("CCL3", 0.444, 3.05, 1.49, 0.1), ("FABP4", 37.617, 17.72, -1.04, 0.1)]:
    equal(balf.loc[gene, "healthy_median"], healthy, 0.006)
    equal(balf.loc[gene, "mild_median"], mild, 0.006)
    equal(balf.loc[gene, "log2_ratio_median"], ratio, 0.01)
    equal(balf.loc[gene, "p_exact"], pvalue, 0.001)
    assert int(balf.loc[gene, "n_group"]) == 3

docking = json.loads((TABLE / "docking_scores.json").read_text())
assert docking["reference_scores"][0] == -10.729
assert docking["CVL218_scores"][0] == -9.509
assert len(docking["reference_scores"]) == len(docking["CVL218_scores"]) == 9
equal(docking["centroid_distances"]["reference_top"], 0.241, 0.001)
equal(docking["centroid_distances"]["CVL218_top"], 0.912, 0.001)
contacts = json.loads((TABLE / "docking_contacts.json").read_text())
top = next(row for row in contacts if row["name"] == "CVL218" and row["rank"] == 1)
expected_contacts = {("HIS862", "ND1"): 3.143, ("GLY863", "N"): 3.145, ("SER904", "OG"): 3.578, ("TYR907", "OH"): 3.419, ("GLU988", "OE2"): 3.845}
for contact in top["contacts"]:
    if (contact["residue"], contact["atom"]) in expected_contacts:
        equal(contact["min_distance"], expected_contacts[(contact["residue"], contact["atom"])], 0.001)
        expected_contacts.pop((contact["residue"], contact["atom"]))
assert not expected_contacts

properties = json.loads((ROOT / "data/raw/pubchem_71488522_property.json").read_text())["PropertyTable"]["Properties"][0]
assert properties["CID"] == 71488522 and properties["MolecularFormula"] == "C17H15FN2O2"
assert properties["InChIKey"] == "ROBJKLPZIPNAMV-UHFFFAOYSA-N"
assert json.loads((ROOT / "data/raw/pubchem_117734810_property.json").read_text())["PropertyTable"]["Properties"][0]["CID"] == 117734810
structure = json.loads((TABLE / "structure_query_validated.json").read_text())
assert all(structure[key]["entries"] == ["8TNB"] for key in ["graph_strict_smiles", "graph_relaxed_stereo_smiles", "graph_strict_inchi"])
assert structure["CVL218_and_P09874"]["http_status"] == 204 and not structure["CVL218_and_P09874"]["entries"]
assert structure["4R6E"]["resolution_A"] == "2.20"
assert structure["8TNB"]["entity_descriptions"][0] == "'De novo designed protein'"
uniprot = json.loads((ROOT / "data/raw/uniprot_P09874.json").read_text())
for feature in uniprot["features"]:
    if feature["type"] == "Active site":
        assert feature["location"]["start"]["value"] == 988
    if feature["type"] == "Domain" and feature["description"] == "PARP catalytic":
        assert [feature["location"]["start"]["value"], feature["location"]["end"]["value"]] == [788, 1014]
registry = json.loads((ROOT / "data/raw/clinicaltrials_cvl218.json").read_text())["studies"][0]["protocolSection"]
assert registry["identificationModule"]["nctId"] == "NCT06078670"
assert registry["statusModule"]["overallStatus"] == "UNKNOWN"
assert registry["statusModule"]["lastKnownStatus"] == "NOT_YET_RECRUITING"
assert registry["statusModule"]["statusVerifiedDate"] == "2023-10"
assert registry["designModule"]["enrollmentInfo"]["count"] == 96
assert registry["designModule"]["designInfo"]["allocation"] == "NON_RANDOMIZED"
assert registry["designModule"]["designInfo"]["maskingInfo"]["masking"] == "NONE"
print("PASS: all numeric/identity assertions against saved primary-derived outputs", flush=True)
print(f"n_infection={len(infection)}, n_blood_genes={len(blood)}, n_BALF_tests={len(balf)}, n_docking_modes=9", flush=True)
