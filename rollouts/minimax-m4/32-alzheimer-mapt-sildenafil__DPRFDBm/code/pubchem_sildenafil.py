import sys,json,os,time
sys.path.insert(0,'/app/analysis')
from net import get
from urllib.parse import quote

def esearch(term):
 r=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'pcassay','term':term,'retmode':'json','retmax':500})
 return r.json()['esearchresult']['idlist']

def concise(aid,outdir='/app/data/raw/pubchem'):
 os.makedirs(outdir,exist_ok=True); p=f'{outdir}/AID{aid}_concise.json'
 if not os.path.exists(p):
  r=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/concise/JSON',stream=True)
  if r.status_code!=200: return None
  with open(p,'wb') as f:
   for c in r.iter_content(1024*1024):
    if c: f.write(c)
 return p

def rows_for(aid,cid='135398744'):
 p=concise(aid)
 if not p: return []
 d=json.load(open(p))['Table']; cols=d['Columns']['Column']; ix={c:i for i,c in enumerate(cols)}
 out=[]
 for row in d['Row']:
  c=row['Cell']
  if c[ix['CID']]==cid or 'sildenafil' in ' '.join(c).lower():
   out.append(dict(zip(cols,c)))
 return out

if __name__=='__main__':
 term=sys.argv[1]
 ids=esearch(term); print('ids',len(ids),ids)
 allrows=[]
 for aid in ids:
  try:
   rr=rows_for(aid); print(aid,len(rr),flush=True)
   for x in rr: x['query']=term; allrows.append(x)
  except Exception as e: print(aid,'ERR',repr(e),flush=True)
 json.dump(allrows,open('/app/analysis/pubchem_sildenafil_rows.json','w'),indent=1)
 print('rows',len(allrows))
