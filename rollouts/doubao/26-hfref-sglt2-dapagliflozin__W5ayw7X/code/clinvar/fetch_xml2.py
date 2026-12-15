import requests, json, time
import xml.etree.ElementTree as ET
from collections import Counter
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
sess=requests.Session()
def get(params, tries=5):
    for i in range(tries):
        try:
            return sess.get(E+"efetch.fcgi" if 'rettype' in params else E+"esearch.fcgi",
                            params=params, timeout=180)
        except Exception as ex:
            time.sleep(2*(i+1))
    raise RuntimeError("failed")
for gene in ["SLC5A2","SLC5A1"]:
    r=get({"db":"clinvar","term":f"{gene}[gene]","retmax":1000,"retmode":"json"})
    ids=r.json()['esearchresult']['idlist']
    out=[]
    for k in range(0,len(ids),50):
        txt=get({"db":"clinvar","id":",".join(ids[k:k+50]),"rettype":"clinvarset","retmode":"xml"}).text
        root=ET.fromstring(txt)
        for cvs in root.iter("ClinVarSet"):
            acc=cvs.find(".//ClinVarAccession")
            sig=cvs.find(".//ClinicalSignificance/Description")
            conds=set()
            for ev in cvs.findall(".//TraitSet/Trait/Name/ElementValue"):
                if ev.text: conds.add(ev.text)
            so=[mc.get("Type") for mc in cvs.findall(".//Measure/MeasureRelationship/SequenceLocation")]
            title=cvs.find(".//Measure/Name/ElementValue")
            out.append({"acc":acc.get("Acc") if acc is not None else None,
                        "sig":sig.text if sig is not None else None,
                        "conditions":sorted(conds),
                        "variant": title.text if title is not None else None})
        time.sleep(0.5)
    json.dump(out, open(f"clinvar/{gene}_clinvar_parsed.json","w"), indent=1)
    cond=Counter(c for r in out for c in r['conditions'])
    sig=Counter(r['sig'] for r in out)
    print("="*70, gene, "records:", len(out))
    print("conditions:", cond.most_common(12))
    print("significance:", sig.most_common(8))
