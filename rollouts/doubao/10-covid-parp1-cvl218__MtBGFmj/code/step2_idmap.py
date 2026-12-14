import pandas as pd, requests, time, json
ids = pd.read_csv('geo/GSE152418_p20047_Study1_RawCounts.txt.gz', sep='\t', usecols=[0]).iloc[:,0].tolist()
mapping = {}
B = 1000
for i in range(0, len(ids), B):
    chunk = ids[i:i+B]
    for attempt in range(5):
        try:
            r = requests.post('https://mygene.info/v3/query',
                data={'q': chunk, 'scopes':'ensembl.gene', 'fields':'symbol', 'species':'human'}, timeout=60)
            r.raise_for_status()
            for rec in r.json():
                q = rec.get('query')
                sym = rec.get('symbol')
                if sym and q not in mapping: mapping[q] = sym
            break
        except Exception as e:
            print('retry', i, e); time.sleep(3)
    if (i//B) % 10 == 0: print(i, len(mapping))
pd.Series(mapping).to_csv('out/ensembl2symbol.csv', header=['symbol'])
print('mapped', len(mapping), 'of', len(ids))
