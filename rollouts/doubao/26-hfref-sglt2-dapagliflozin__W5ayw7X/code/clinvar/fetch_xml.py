import requests, json, time
import xml.etree.ElementTree as ET
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
for gene in ["SLC5A2","SLC5A1"]:
    ids=requests.get(E+"esearch.fcgi", params={"db":"clinvar","term":f"{gene}[gene]","retmax":1000,"retmode":"json"}, timeout=60).json()['esearchresult']['idlist']
    out=[]
    for k in range(0,len(ids),100):
        params={"db":"clinvar","id":",".join(ids[k:k+100]),"rettype":"clinvarset","retmode":"xml"}
        txt=requests.get(E+"efetch.fcgi", params=params, timeout=180).text
        root=ET.fromstring(txt)
        for cvs in root.findall("ClinVarSet"):
            acc=cvs.find(".//ClinVarAccession")
            sig=cvs.find(".//ClinicalSignificance/Description")
            conditions=[e.text for e in cvs.findall(".//TraitSet/Trait/Name/ElementValue")]
            conseq=[e.text for e in cvs.findall(".//MolecularConsequence")]
            so=[c.get("Type") for c in cvs.findall(".//MolecularConsequence")]
            out.append({"acc":acc.get("Acc") if acc is not None else None,
                        "sig":sig.text if sig is not None else None,
                        "conditions":sorted(set(x for x in conditions if x)),
                        "so":sorted(set(so))})
        time.sleep(0.4)
    json.dump(out, open(f"clinvar/{gene}_clinvar_parsed.json","w"), indent=1)
    from collections import Counter
    cond=Counter(c for r in out for c in r['conditions'])
    print("="*70, gene, "records parsed:", len(out))
    print("conditions:", cond.most_common(15))
