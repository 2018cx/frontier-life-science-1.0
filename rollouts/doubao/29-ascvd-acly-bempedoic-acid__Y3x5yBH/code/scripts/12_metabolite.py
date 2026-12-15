import sys; sys.path.insert(0,"scripts")
from httphelp import Robust
import json
H=Robust()
props="MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,IUPACName,InChIKey"
r=H.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71462327/property/{props}/JSON",tries=15)
meta=r.json()["PropertyTable"]["Properties"][0]
json.dump(meta, open("data/pubchem_bempedoylCoA_props.json","w"), indent=1)
print("CID 71462327:"); print(json.dumps(meta,indent=1))
r=H.get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71462327/synonyms/JSON",tries=15)
syns=r.json()["InformationList"]["Information"][0]["Synonym"]
print("synonyms:",syns[:12])
json.dump(syns, open("data/pubchem_bempedoylCoA_synonyms.json","w"))
r=H.get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71462327/SDF?record_type=2d",tries=15)
open("data/bempedoyl_CoA_2d.sdf","w").write(r.text)
print("sdf bytes:",len(r.text))
# RCSB CCD record of bempedoic acid
d=H.get("https://data.rcsb.org/rest/v1/core/chemcomp/A1JTY",tries=15).json()
cc=d["chem_comp"]; desc=d.get("rcsb_chem_comp_descriptor",{})
json.dump({"name":cc.get("name"),"formula":cc.get("formula"),"mw":cc.get("formula_weight"),
           "SMILES":desc.get("SMILES"),"InChIKey":desc.get("InChIKey"),"InChI":desc.get("InChI")},
          open("data/rcsb_chemcomp_A1JTY.json","w"), indent=1)
print("\nRCSB A1JTY:",json.dumps(json.load(open("data/rcsb_chemcomp_A1JTY.json")),indent=1))
