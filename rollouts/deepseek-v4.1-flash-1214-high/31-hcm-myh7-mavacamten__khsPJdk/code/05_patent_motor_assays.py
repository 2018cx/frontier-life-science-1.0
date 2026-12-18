#!/usr/bin/env python3
"""Extract primary assay values for mavacamten from US9585883B2.

The patent contains compound identities, assay methods, and numerical result
tables. This script uses those primary entries and deliberately does not use
the patent's mechanistic narrative as an input conclusion.
"""

import html
import json
import re
from pathlib import Path

import requests

DATA = Path("/app/analysis/data")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

patent_url = "https://patents.google.com/patent/US9585883B2/en"
patent_path = DATA / "patent_US9585883.html"
if patent_path.exists():
    patent_html = patent_path.read_text()
else:
    response = requests.get(patent_url, headers={"User-Agent": "Mozilla/5.0"}, timeout=30)
    response.raise_for_status()
    patent_html = response.text
    patent_path.write_text(patent_html)
text = " ".join(html.unescape(re.sub(r"<[^>]+>", " ", patent_html)).split())

pubchem = requests.get(
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/"
    "property/Title,MolecularFormula,SMILES/JSON",
    timeout=30,
).json()["PropertyTable"]["Properties"][0]

compound_name = re.search(
    r"Example 1 Preparation of (.+?)\s+Compound 1\.1", text, flags=re.I
)
table3 = re.search(
    r"TABLE 3 Relative activities of \(S\) and \(R\) stereoisomers a.*?"
    r"Cmpd IC50 IC50 Cmpd IC50 IC50 No\. \(pCa 75 \) \(pCa 50 \) No\."
    r"(.*?)a assay conducted",
    text,
    flags=re.I,
)
if not table3:
    raise RuntimeError("Could not locate primary Table 3 values")

compound1 = re.search(
    r"\b1\s+([0-9.]+)\s+[^ ]+?M\s+([0-9.]+)\s+[^ ]+?M",
    table3.group(1),
)
if not compound1:
    raise RuntimeError("Could not extract compound 1 IC50 row from Table 3")

table4 = re.search(
    r"TABLE 4 Inhibition of Cardiomyocyte Contraction by Selected Compounds a "
    r"ID Activity at 0\.3 uM Activity at 1\.0 uM(.*?)"
    r"a \+ represents",
    text,
    flags=re.I,
)
table5 = re.search(
    r"TABLE 5 Inhibition of Contractility in Rat by Selected Compounds a "
    r"% Reduction in Fractional ID Shortening 3 h post-dose(.*?)"
    r"a \+ represents",
    text,
    flags=re.I,
)
if not table4 or not table5:
    raise RuntimeError("Could not locate primary contractility tables")

compound1_table4 = re.search(
    r"(?:^|\s)1\s+(\+\+\+|\+\+|n\.d\.)\s+(\+\+\+|\+\+|n\.d\.)",
    table4.group(1),
)
compound1_table5 = re.search(
    r"(?:^|\s)1\s+(\+\+\+)", table5.group(1)
)

protocol_checks = {
    "bovine_cardiac_myosin": "bovine cardiac myosin" in text,
    "skinned_myofibrils": "skinned myofibrils" in text,
    "adp_release_coupled_nadh": all(
        phrase in text
        for phrase in ["release of ADP", "NADH", "pyruvate kinase", "lactate dehydrogenase"]
    ),
    "pCa50_and_pCa75_conditions": "pCa 50" in text and "pCa 75" in text,
}
if not all(protocol_checks.values()):
    raise RuntimeError("Biochemical assay protocol terms were not all found")

summary = {
    "primary_record_url": patent_url,
    "compound_identity": {
        "identity_evidence": compound_name.group(1) if compound_name else None,
        "pubchem_title": pubchem["Title"],
        "pubchem_formula": pubchem["MolecularFormula"],
        "patent_observed_mass_MH_plus": 274,
        "pubchem_formula_matches_example1_name": pubchem["MolecularFormula"]
        == "C15H19N3O2",
    },
    "biochemical_assay": {
        "protocol_checks": protocol_checks,
        "measurement": "concentration required to inhibit ADP-release-coupled myosin activity",
        "compound1_ic50_uM_pCa75": float(compound1.group(1)),
        "compound1_ic50_uM_pCa50": float(compound1.group(2)),
        "assay_myosin_concentration_uM": 0.5,
        "reported_precision_limit": "values below 1.0 uM are approximate at 0.5 uM myosin",
    },
    "functional_contractility": {
        "rat_ventricular_myocyte_0.3_uM_fractional_shortening_inhibition_band": (
            compound1_table4.group(1) if compound1_table4 else None
        ),
        "rat_ventricular_myocyte_1.0_uM_fractional_shortening_inhibition_band": (
            compound1_table4.group(2) if compound1_table4 else None
        ),
        "table4_code_definitions": {
            "++": "33 to 66 percent fractional-shortening inhibition",
            "+++": "greater than 66 percent fractional-shortening inhibition",
        },
        "rat_4_mg_kg_oral_3h_fractional_shortening_reduction_band": (
            compound1_table5.group(1) if compound1_table5 else None
        ),
        "table5_code_definition": {
            "+++": "greater than 30 percent reduction from baseline"
        },
    },
    "limits": [
        "The biochemical protein is bovine cardiac myosin, not purified human MYH7.",
        "The patent reports one apparent IC50 per condition without replicates or confidence intervals in this table.",
        "The functional models use rat ventricular myocytes and rats; species extrapolation requires independent evidence.",
    ],
}
(OUT / "patent_motor_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
