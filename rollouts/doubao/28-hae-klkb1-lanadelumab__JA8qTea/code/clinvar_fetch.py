import requests, time, json
from collections import Counter
s=requests.Session(); BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
def esearch_ids(term):
    r=s.get(BASE+"/esearch.fcgi",params={"db":"clinvar","term":term,"retmode":"json","retmax":0},timeout=45).json()["esearchresult"]
    n=int(r["count"]); ids=[]
    for start in range(0,n,200):
        rr=s.get(BASE+"/esearch.fcgi",params={"db":"clinvar","term":term,"retmode":"json","retstart":start,"retmax":200},timeout=45).json()["esearchresult"]
        ids+=rr["idlist"]; time.sleep(0.35)
    return ids
def esummary(ids):
    out=[]
    for i in range(0,len(ids),200):
        r=s.get(BASE+"/esummary.fcgi",params={"db":"clinvar","id":",".join(ids[i:i+200]),"retmode":"json"},timeout=90).json()
        for uid in r["result"]["uids"]:
            rec=r["result"][uid]
            gc=rec.get("germline_classification") or {}
            traits=[t.get("trait_name") for t in gc.get("trait_set",[])]
            out.append({"title":rec.get("title"),"sig":gc.get("description","?"),
                        "traits":traits,"protein_change":rec.get("protein_change"),
                        "conseq":rec.get("molecular_consequence_list")})
        time.sleep(0.35)
    return out
genes=["SERPING1","F12","PLG","KNG1","ANGPT1","MYOF","HS3ST6","KLKB1"]
allout={}
for g in genes:
    term=f'{g}[gene] AND angioedema[all]' if g!="KLKB1" else f'{g}[gene]'
    ids=esearch_ids(term); recs=esummary(ids); allout[g]=recs
    print("\n###",g,"n=",len(recs))
    print(" sig:",Counter(r["sig"] for r in recs).most_common(8))
    pc=Counter(p for r in recs for p in r["traits"])
    print(" traits:",pc.most_common(8))
    plp=[r for r in recs if r["sig"] in ("Pathogenic","Likely pathogenic","Pathogenic/Likely pathogenic")]
    for r in plp[:7]: print("  P/LP:",r["title"][:100])
json.dump(allout,open("clinvar_records.json","w"),indent=1)
