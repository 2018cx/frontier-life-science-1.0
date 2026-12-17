from pathlib import Path
import json
import requests

ROOT = Path("/app/analysis/raw")
ROOT.mkdir(parents=True, exist_ok=True)
session = requests.Session()
session.headers.update({"User-Agent": "fabry-target-evidence/1.0"})


def fetch(url, params=None):
    response = session.get(url, params=params, timeout=120)
    response.raise_for_status()
    return response


# Canonical human GLA sequence and annotations.
for filename, url in {
    "uniprot_P06280.fasta": "https://rest.uniprot.org/uniprotkb/P06280.fasta",
    "uniprot_P06280.json": "https://rest.uniprot.org/uniprotkb/P06280.json",
}.items():
    (ROOT / filename).write_bytes(fetch(url).content)

# ClinVar gene-linked variation record identifiers; fetch_clinvar_summary.py
# obtains the corresponding ESummary records in rate-limited batches.
base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
term = "GLA[gene]"
result = fetch(
    base + "esearch.fcgi",
    {"db": "clinvar", "term": term, "retmode": "json", "retmax": 3000},
).json()["esearchresult"]
ids = result["idlist"]
(ROOT / "clinvar_GLA_esearch.json").write_text(
    json.dumps({"term": term, "count": result["count"], "ids": ids}, indent=2)
)

# Experimental coordinates and X-ray reflection data used for the ligand-omit map.
for pdb in ("3S5Y", "3GXN", "3HG2"):
    (ROOT / f"{pdb}.cif").write_bytes(
        fetch(f"https://files.rcsb.org/download/{pdb}.cif").content
    )
    metadata = fetch(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}").json()
    (ROOT / f"{pdb}_entry.json").write_text(json.dumps(metadata, indent=2))
for pdb in ("3S5Y", "3HG2"):
    (ROOT / f"{pdb}-sf.cif").write_bytes(
        fetch(f"https://files.rcsb.org/download/{pdb}-sf.cif").content
    )

# PubChem chemical identity records; the active moiety is checked against the
# deposited PDB ligand with its stereochemical InChIKey.
for filename, url in {
    "migalastat_pubchem.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/SDF?record_type=2d",
    "migalastat_pubchem.json": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/CanonicalSMILES,IsomericSMILES,IUPACName,MolecularFormula/JSON",
}.items():
    (ROOT / filename).write_bytes(fetch(url).content)
(ROOT / "DGJ_chemcomp.json").write_bytes(
    fetch("https://data.rcsb.org/rest/v1/core/chemcomp/DGJ").content
)
print(f"Fetched {len(ids)} ClinVar gene-linked UIDs, UniProt, 3 PDB coordinate sets, reflection data, and drug identity records.")
