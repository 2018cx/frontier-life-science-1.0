import os,json,sys
import numpy as np,pandas as pd
sys.path.insert(0,'/app/analysis')
from net import get
OUT='/app/analysis/tables'; RAW='/app/data/raw/pubchem'; os.makedirs(OUT,exist_ok=True); os.makedirs(RAW,exist_ok=True)
CID='135398744'
# 1) indexed search
queries=['sildenafil[SYNT] AND MAPT[GSYM]','sildenafil[SYNT] AND PDE5A[GSYM]','sildenafil[SYNT] AND tau[PTN]']
search=[]
for q in queries:
 r=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'pcassay','term':q,'retmode':'json','retmax':500})
 d=r.json()['esearchresult']; search.append({'query':q,'count':int(d['count']),'aids':d['idlist']})
json.dump(search,open(f'{OUT}/pubchem_search_results.json','w'),indent=1)
print('search',search)
# 2) tau concise records
tau=[]
for aid in ['1460','1468']:
 p=f'{RAW}/AID{aid}_concise.json'
 if not os.path.exists(p):
  r=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/concise/JSON',stream=True)
  with open(p,'wb') as f:
   for c in r.iter_content(1024*1024):
    if c: f.write(c)
 d=json.load(open(p))['Table']; cols=d['Columns']['Column']; ix={c:i for i,c in enumerate(cols)}
 for row in d['Row']:
  c=row['Cell']
  if c[ix['CID']]==CID: tau.append(dict(zip(cols,c)))
tau=pd.DataFrame(tau); tau.to_csv(f'{OUT}/pubchem_tau_concise_sildenafil.tsv',sep='\t',index=False)
print('\ntau concise'); print(tau.to_string(index=False))
# 3) full per-SID records, map tids to names/concentrations
full=[]
for _,row in tau.iterrows():
 aid=row['AID']; sid=row['SID']
 r=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/JSON',params={'sid':sid})
 p=f'{RAW}/AID{aid}_SID{sid}.json'; open(p,'wb').write(r.content)
 d=r.json()['PC_AssaySubmit']; results={x['tid']:x for x in d['assay']['descr']['results']}
 data=d['data'][0]['data']; rec={'AID':aid,'SID':sid,'CID':CID}
 for x in data:
  tid=x['tid']; val=x['value']; name=results.get(tid,{}).get('name',str(tid))
  if 'sval' in val: rec[name]=val['sval']
  elif 'fval' in val: rec[name]=val['fval']
  elif 'ival' in val: rec[name]=val['ival']
  else: rec[name]=str(val)
 full.append(rec)
full=pd.DataFrame(full); full.to_csv(f'{OUT}/pubchem_tau_full_sildenafil.tsv',sep='\t',index=False)
print('\ntau full'); print(full.to_string(index=False))
# 4) PDE5A concise rows from prior query output
pde=pd.read_json('/app/analysis/pubchem_sildenafil_rows.json') if os.path.exists('/app/analysis/pubchem_sildenafil_rows.json') else pd.DataFrame()
if len(pde):
 pde['val_uM']=pd.to_numeric(pde['Activity Value [uM]'],errors='coerce')
 x=pde[(pde['Target GeneID'].astype(str)=='8654')|(pde['Target Accession']=='O76074')]
 x.to_csv(f'{OUT}/pubchem_pde5a_sildenafil.tsv',sep='\t',index=False)
 y=x[(x['Activity Outcome']=='Active')&x.val_uM.notna()]
 print('\nPDE5A active rows',len(y),'AIDs',y.AID.nunique(),'range',y.val_uM.min(),y.val_uM.max(),'median',y.val_uM.median())
 print(y[['AID','SID','val_uM','Activity Name','Assay Name']].sort_values('val_uM').to_string(index=False))
# 5) assay summaries
summ=[]
for aid in ['1460','1468']:
 d=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/summary/JSON').json()['AssaySummaries']['AssaySummary'][0]
 summ.append({k:d.get(k) for k in ['AID','Name','SourceName','SourceID','Method','Target','SIDCountAll','SIDCountActive','SIDCountInactive','SIDCountInconclusive','Protocol','Description']})
json.dump(summ,open(f'{OUT}/pubchem_tau_assay_summaries.json','w'),indent=1,default=str)
print('\nassay summaries saved')
