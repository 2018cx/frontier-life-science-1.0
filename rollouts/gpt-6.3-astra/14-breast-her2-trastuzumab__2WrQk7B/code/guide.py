import pandas as pd,requests,concurrent.futures as cf
m=pd.read_csv('AvanaGuideMap.csv');keys=sorted(m.sgRNA.unique());ix={x:i for i,x in enumerate(keys)};n=3173505617;w=n/len(keys);url='https://ndownloader.figshare.com/files/43346409'
sel=m[m.UsedByChronos & m.Gene.str.split().str[0].isin('ERBB2 GRB7 STARD3 PGAP3 MIEN1 ERBB3'.split())];print(sel[['Gene','sgRNA']])
def find(k):
 p=int(w*(ix[k]+2));
 for j in range(6):
  try:
   r=requests.get(url,headers={'Range':f'bytes={p-110000}-{p+110000}'},timeout=45);assert r.status_code==206
   rows=r.text.splitlines()[1:-1];d={x[:20]:x for x in rows}
   if k in d:return d[k]
   key=rows[len(rows)//2][:20];p+=round((ix[k]-ix[key])*w)
  except Exception as e:print(k,e,flush=True)
 print('missing',k);return ''
with cf.ThreadPoolExecutor(6) as pool,open('guides.csv','w') as out:
 out.write(open('header').readline())
 for row in pool.map(find,sel.sgRNA):print(row[:21],flush=True);out.write(row+'\n');out.flush()
