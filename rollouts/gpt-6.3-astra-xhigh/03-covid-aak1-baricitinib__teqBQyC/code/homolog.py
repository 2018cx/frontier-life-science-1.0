from fetch import *
import json
from rdkit import Chem

key = Chem.MolToInchiKey(Chem.MolFromMolFile("raw/baricitinib.sdf"))
q = {
    "query": {
        "type": "terminal",
        "service": "text_chem",
        "parameters": {
            "attribute": "rcsb_chem_comp_descriptor.InChIKey",
            "operator": "exact_match",
            "value": key,
        },
    },
    "return_type": "entry",
}
r = requests.get(
    "https://search.rcsb.org/rcsbsearch/v2/query",
    params={"json": json.dumps(q)},
    timeout=30,
)
data = r.json()
Path("raw/rcsb_key.json").write_text(json.dumps([q, data], indent=2))
print(key, data)
ids = [x["identifier"] for x in data["result_set"]]
files = {p + ".pdb": "https://files.rcsb.org/download/" + p + ".pdb" for p in ids}
files["BMP2K.fa"] = "https://rest.uniprot.org/uniprotkb/Q9NSY1.fasta"
with cf.ThreadPoolExecutor(4) as pool:
    rows = list(pool.map(fetch, files.items()))
Path("homolog.tsv").write_text("\n".join(rows))
for p in ids:
    print(
        p,
        [
            s.strip()
            for s in (raw / (p + ".pdb")).read_text().splitlines()
            if s.startswith(("DBREF ", "HET   ", "REMARK   2 RESOLUTION"))
        ][:9],
    )
