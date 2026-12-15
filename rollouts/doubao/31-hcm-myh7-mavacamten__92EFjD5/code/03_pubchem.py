import requests, time, json
S=requests.Session()
base="https://pubchem.ncbi.nlm.nih.gov/rest/pug"
def get(url, tries=6):
    for t in range(tries):
        try:
            r=S.get(url,timeout=60)
            if r.status_code==200 and r.content: return r
        except Exception as e:
            print("retry",t,e)
        time.sleep(2+2*t)
    raise RuntimeError("failed "+url)
cid=117761397
p=get(f"{base}/compound/cid/{cid}/property/IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,InChIKey/JSON")
open("/app/data/pubchem/props.json","wb").write(p.content)
print(json.dumps(p.json(),indent=1))
for rec,fn in [("3d","mavacamten_3d.sdf"),("2d","mavacamten_2d.sdf")]:
    r=get(f"{base}/compound/cid/{cid}/SDF?record_type={rec}")
    open(f"/app/data/pubchem/{fn}","wb").write(r.content)
    print(fn, len(r.content),"bytes")
syn=get(f"{base}/compound/cid/{cid}/synonyms/JSON")
open("/app/data/pubchem/synonyms.json","wb").write(syn.content)
print("synonyms:", syn.json()["InformationList"]["Information"][0]["Synonym"][:8])
