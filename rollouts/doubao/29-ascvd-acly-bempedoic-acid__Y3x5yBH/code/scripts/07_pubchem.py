import requests, json, time
S=requests.Session(); S.headers.update({"User-Agent":"Mozilla/5.0 research"})
def get(url, tries=4):
    for t in range(tries):
        try:
            r=S.get(url,timeout=60); r.raise_for_status(); return r
        except Exception as e:
            print("retry",t,repr(e)[:100]); time.sleep(3)
    raise RuntimeError(url)
props="MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,IUPACName,InChIKey,InChI"
r=get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/property/{props}/JSON")
info=r.json()["PropertyTable"]["Properties"][0]
json.dump(info, open("data/pubchem_bempedoic_props.json","w"), indent=1)
print(json.dumps(info, indent=1))
# name searches for metabolite forms
for q in ["bempedoyl-CoA","bempedoic acid coenzyme A","bempedoyl coenzyme A","bempedoic acid-CoA"]:
    r=get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"+requests.utils.quote(q)+"/cids/JSON")
    print(q, "->", r.json().get("IdentifierList",{}).get("CID", r.json()))
    time.sleep(0.5)
# synonyms of parent to find metabolite naming
r=get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/synonyms/JSON")
syns=r.json()["InformationList"]["Information"][0]["Synonym"]
print("n synonyms:",len(syns))
print([s for s in syns if "coa" in s.lower() or "coenzyme" in s.lower() or "thioester" in s.lower()][:10])
json.dump(syns, open("data/pubchem_bempedoic_synonyms.json","w"))
