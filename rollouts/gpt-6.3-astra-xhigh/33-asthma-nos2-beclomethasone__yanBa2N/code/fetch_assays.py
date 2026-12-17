from geo import *
import pandas as pd, numpy as np, json
from scipy.optimize import least_squares
from rdkit import Chem

out = base / "tables"
term = '(NOS2[GSYM] OR P35228[UPAC] OR iNOS[ANAM] OR "inducible nitric oxide synthase"[ANAM]) NOT (ChEMBL[SNME] OR BindingDB[SNME])'
u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ids = get(
    u + "esearch.fcgi",
    params={"db": "pcassay", "term": term, "retmode": "json", "retmax": 800},
).json()["esearchresult"]["idlist"]
time.sleep(0.5)
aa = get(
    u + "esummary.fcgi",
    params={"db": "pcassay", "id": ",".join(ids), "retmode": "json"},
).json()["result"]
df = pd.DataFrame(
    [
        {
            k: aa[i][k]
            for k in [
                "aid",
                "currentsourcename",
                "assayname",
                "targetcount",
                "totalsidcount",
            ]
        }
        for i in ids
    ]
)
print(term, len(df))
print(df.to_string(index=False, max_colwidth=90))
df.to_csv(out / "assay_designs.csv", index=False)
url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/720691/"
s = get(url + "description/JSON").json()["PC_AssayContainer"][0]["assay"]["descr"]
print(s["protocol"])
(raw / "720691protocol.txt").write_text("\n".join(s["protocol"]))
subs = "20469,21700,62965,9934186,5743,5754,2244,2519,1983,444036"
source = Path("/tmp/grsub.csv")
text = source.read_text() if source.exists() else get(url + "CSV?cid=" + subs).text
rows = []
for x in list(csv.DictReader(io.StringIO(text)))[5:]:
    cid, sid, key = (
        int(x["PUBCHEM_CID"]),
        x["PUBCHEM_SID"],
        Chem.MolToInchiKey(Chem.MolFromSmiles(x["PUBCHEM_EXT_DATASOURCE_SMILES"])),
    )
    for k, v in x.items():
        m = re.fullmatch(
            r"(Ratio|W460|W530)-Activity at ([.\d]+) uM-Replicate_(\d+)", k
        )
        if m and v:
            rows.append([cid, sid, key, int(m[3]), m[1], float(m[2]) * 1000, float(v)])
d = pd.DataFrame(rows, columns=["cid", "sid", "key", "rep", "readout", "nM", "signal"])
d.to_csv(raw / "AID720691.csv", index=False)
print(d[["cid", "key"]].drop_duplicates())
print("requested without curves", set(map(int, subs.split(","))) - set(d.cid))
