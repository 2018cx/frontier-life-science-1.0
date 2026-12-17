"""Summarize independently retrieved summary-statistic, primary-paper and structure data."""
from pathlib import Path
import json
import xml.etree.ElementTree as ET
from bs4 import BeautifulSoup

ROOT = Path("/app/analysis")

def page_text(pmc):
    if pmc == "275441":
        root = ET.parse(ROOT / "data/PMC275441.xml").getroot()
        abstract = root.find(".//abstract")
        return " ".join("".join(abstract.itertext()).split())
    soup = BeautifulSoup((ROOT / f"data/PMC{pmc}_html.html").read_text(), "html.parser")
    return " ".join(soup.get_text(" ", strip=True).split())

extracts = {}
for pmc, terms in {
    "275441": [
        "reduced mean arterial blood pressure (MAP) in awake, freely moving animals",
        "Y-27632 reduced MAP to the same extent in control and SMAKO mice",
        "Depolarization-induced contraction was abolished",
        "development of myogenic tone in response to intravascular pressure",
        "50% of the PE-induced resistance",
    ],
    "5383720": [
        "nifedipine caused a concentration-dependent decrease",
        "Voltages for half-maximal inactivation",
        "maximum VDCC current density of −7.30 ± 0.35 pA/pF",
    ],
    "11033928": [
        "The IC 50 values of nifedipine block were 22 ± 2 nM",
        "The IC 50 value was 39 ± 5 nM",
    ],
    "1565598": [
        "The average pIC 50 values",
    ],
    "1160618": [
        "KD values for nifedipine were identical",
        "k1R = 1.0 x 10(6)",
    ],
}.items():
    text = page_text(pmc)
    found = {}
    for term in terms:
        at = text.lower().find(term.lower())
        found[term] = text[max(0, at - 180):at + 700] if at >= 0 else None
    extracts[pmc] = found

sbp = json.loads((ROOT / "results/SBP_CACNA1C.json").read_text())
dbp = json.loads((ROOT / "results/DBP_CACNA1C.json").read_text())
human = json.loads((ROOT / "results/6JP5_nifedipine_contacts.json").read_text())
vascular_pIC50, cardiac_pIC50 = 7.78, 6.95
out = {
    "BP_locus": {
        "source": "Pan-UK Biobank continuous-SBP/DBP both-sexes combined medication-adjusted raw summary statistics; indexed rows at GRCh37 CACNA1C coordinates",
        "threshold_neglog10p": -__import__("math").log10(5e-8),
        "SBP_n_variants": sbp["n_variants"],
        "SBP_n_at_threshold": sbp["n_p_lt_5e8"],
        "SBP_top": sbp["top_variants"][0],
        "DBP_n_variants": dbp["n_variants"],
        "DBP_n_at_threshold": dbp["n_p_lt_5e8"],
        "DBP_top": dbp["top_variants"][0],
        "interpretation": "regional association only; no causal variant, gene colocalization or channel mechanism inferred",
    },
    "human_ex_vivo_vascular_to_cardiac_potency_ratio_from_reported_pIC50": {
        "vascular_pIC50": vascular_pIC50,
        "cardiac_pIC50": cardiac_pIC50,
        "ratio_10_to_power_difference": 10 ** (vascular_pIC50 - cardiac_pIC50),
    },
    "structure": human,
    "primary_paper_text_extracts": extracts,
}
(ROOT / "results/evidence_summary.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps({
    "BP_locus": out["BP_locus"],
    "human_ex_vivo_vascular_to_cardiac_potency_ratio_from_reported_pIC50":
        out["human_ex_vivo_vascular_to_cardiac_potency_ratio_from_reported_pIC50"],
    "PDB_structure": {
        "pdb": human["pdb"],
        "title": human["title"],
        "resolution_A": human["resolution_A"],
        "contact_residue_count_within_5_A": len(human["contact_residues"]),
        "channel": human["chain_protein_description"],
        "ligand": human["ligand_name"],
    },
    "text_extracts": {
        pmc: {term: (ex[:280] if ex else None) for term, ex in vals.items()}
        for pmc, vals in extracts.items()
    },
}, indent=2))
