import requests, json, time
from collections import Counter
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
for gene in ["SLC5A2","SLC5A1"]:
    r=requests.get(E+"esearch.fcgi", params={"db":"clinvar","term":f"{gene}[gene]","retmax":1000,"retmode":"json"}, timeout=60).json()
    ids=r['esearchresult']['idlist']
    recs=[]
    for k in range(0,len(ids),200):
        summ=requests.get(E+"esummary.fcgi", params={"db":"clinvar","id":",".join(ids[k:k+200]),"retmode":"json"}, timeout=120).json()
        recs += [summ['result'][i] for i in ids[k:k+200]]
        time.sleep(0.4)
    json.dump(recs, open(f"clinvar/{gene}_clinvar.json","w"))
    sig=Counter(); traits=Counter(); vart=Counter()
    for rec in recs:
        sig[rec.get('germline_classification',{}).get('description','?')]+=1
        vart[rec.get('variation_type','?')]+=1
        for t in rec.get('trait_set',[]):
            traits[t.get('trait_name','?')]+=1
    print('='*70); print(gene, "n =", len(recs))
    print(" variation types:", dict(vart.most_common()))
    print(" germline significance:", dict(sig.most_common(10)))
    print(" traits:", dict(traits.most_common(14)))
