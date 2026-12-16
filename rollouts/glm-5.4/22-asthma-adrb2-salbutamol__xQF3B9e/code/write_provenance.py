"""Record source URLs and checksums for files actually used in the report."""
import hashlib
import json
from pathlib import Path

ROOT = Path("/app")
SOURCES = [
    ("GEO GSE58434 FPKM matrix", "GSE58434_All_Sample_FPKM_Matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/suppl/GSE58434_All_Sample_FPKM_Matrix.txt.gz"),
    ("GEO GSE58434 sample metadata", "GSE58434_samples.soft.txt",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58434&targ=gsm&form=text&view=full"),
    ("GEO GSE52778 FPKM matrix", "GSE52778_All_Sample_FPKM_Matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/GSE52778_All_Sample_FPKM_Matrix.txt.gz"),
    ("GEO GSE52778 sample metadata", "GSE52778_samples.soft.txt",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778&targ=gsm&form=text&view=full"),
    ("PubChem salbutamol properties", "pubchem_salbutamol_properties.json",
     "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/salbutamol/property/Title,CanonicalSMILES,IsomericSMILES,MolecularFormula,MolecularWeight/JSON"),
    ("PubChem salbutamol 2D SDF", "salbutamol_2d.sdf",
     "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/SDF?record_type=2d"),
    ("NCATS Tox21 ADRB2 agonist qHTS AID 1963593", "pubchem_aid_1963593.json",
     "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1963593/JSON"),
    ("Salbutamol SID 144207998 extracted qHTS record", "adrb2_qhts_salbutamol_sid144207998.json",
     "Extracted by matching SID in AID 1963593; see analyze_qhts.py"),
    ("Salbutamol SID 170465034 extracted qHTS record", "adrb2_qhts_salbutamol_sid170465034.json",
     "Extracted by matching SID in AID 1963593; see analyze_qhts_second.py"),
]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


records = []
for description, filename, url in SOURCES:
    path = ROOT / "data" / filename
    records.append({
        "description": description, "file": str(path), "url_or_origin": url,
        "bytes": path.stat().st_size, "sha256": digest(path),
    })
output = {
    "access_date": "2026-12-14",
    "records": records,
    "excluded_from_evidence": [
        "ChEMBL-imported PubChem assay JSON files located during discovery",
        "Publisher activity calls, drug labels, reviews, and other prohibited conclusion sources",
        "Authors' supplied differential-expression tables",
    ],
}
(ROOT / "analysis" / "provenance.json").write_text(json.dumps(output, indent=2) + "\n")
print(f"Wrote provenance for {len(records)} used source files")
