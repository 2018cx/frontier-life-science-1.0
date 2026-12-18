import gzip, json, os, requests, time
counts='/app/analysis/data/GSE261050_gene_counts_all.csv.gz'
out='/app/analysis/data/mygene_map.json'
if not os.path.exists(out):
    with gzip.open(counts,'rt') as f:
        ids=[line.split(',',1)[0] for _,line in zip(range(1_000_000),f) if line[:1] != ',']
    print('ensembl ids',len(ids))
    mapping={}
    for pos in range(0,len(ids),1000):
        batch=ids[pos:pos+1000]
        payload={'q':','.join(batch),'scopes':'ensembl.gene','fields':'symbol,name','species':'human'}
        for attempt in range(4):
            try:
                r=requests.post('https://mygene.info/v3/query',data=payload,timeout=30)
                r.raise_for_status(); res=r.json(); break
            except Exception:
                if attempt==3: raise
                time.sleep(2)
        for item in res:
            q=item.get('query'); sym=item.get('symbol') or ''
            mapping[q]={'symbol':sym,'name':item.get('name','')}
        if pos%10000==0: print(pos,len(mapping),flush=True)
    json.dump(mapping,open(out,'w'))
print('mapped',len(json.load(open(out))))
