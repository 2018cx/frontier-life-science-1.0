import sys; sys.path.insert(0,"scripts")
from httphelp import Robust
import json
H=Robust()
props="MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,IUPACName,InChIKey,InChI"
r=H.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/property/{props}/JSON",tries=15)
info=r.json()["PropertyTable"]["Properties"][0]
json.dump(info, open("data/pubchem_bempedoic_props.json","w"), indent=1)
print("BEMPEDOIC ACID CID 10472693:"); print(json.dumps(info,indent=1))
for q in ["bempedoyl-CoA","bempedoic acid coenzyme A","bempedoyl coenzyme A","bempedoic acid-CoA","bempedoic acid coenzyme A thioester"]:
    try:
        rr=H.get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"+q.replace(" ","%20")+"/cids/JSON",tries=8)
        print(q,"->",rr.json().get("IdentifierList",{}).get("CID",rr.json()))
    except Exception as e:
        print(q,"FAIL",repr(e)[:80])
# 2D SDF + 3D SDF
for rec,fn in [("2d","data/bempedoic_acid_2d.sdf"),("3d","data/bempedoic_acid_3d.sdf")]:
    r=H.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/SDF?record_type={rec}",tries=15)
    open(fn,"w").write(r.text); print("saved",fn,len(r.text),"bytes")
