import sys, json, time; sys.path.insert(0,"/app/analysis")
from fetch import get
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def esearch(term, db="gds", n=40):
    r = get(E+"esearch.fcgi", params={"db":db,"term":term,"retmode":"json","retmax":n})
    d = r.json()["esearchresult"]
    return d.get("idlist", []), d.get("count")
def esum(ids, db="gds"):
    if not ids: return {}
    r = get(E+"esummary.fcgi", params={"db":db,"id":",".join(ids),"retmode":"json"})
    return r.json().get("result", {})
terms = [
 'stomach[Title] AND "single cell"[All Fields] AND Homo sapiens[Organism] AND gse[Entry Type]',
 'gastric[Title] AND "single-cell"[All Fields] AND Homo sapiens[Organism] AND gse[Entry Type]',
 'parietal cell[Title] AND Homo sapiens[Organism] AND gse[Entry Type]',
 'Atp4a[All Fields] AND gse[Entry Type]',
 'ATP4A[All Fields] AND knockout[All Fields] AND gse[Entry Type]',
 'omeprazole[Title] AND gse[Entry Type]',
 'omeprazole[All Fields] AND stomach[All Fields] AND gse[Entry Type]',
 'gastroesophageal reflux[Title] AND Homo sapiens[Organism] AND gse[Entry Type]',
 'peptic ulcer[Title] AND Homo sapiens[Organism] AND gse[Entry Type]',
]
for t in terms:
    ids, cnt = esearch(t)
    print(f"\n### {t}\n  count={cnt} ids={ids[:20]}")
    if ids:
        s = esum(ids[:20])
        for i in ids[:20]:
            d = s.get(i, {})
            print(f"   GSE{d.get('gse','?')}  {d.get('title','')[:95]}  | n={d.get('n_samples')} | {d.get('taxon','')}")
    time.sleep(0.4)
