import requests,concurrent.futures,json,pathlib
p=pathlib.Path('data/raw')
ct=['propranolol AND asthma','(nadolol OR metoprolol OR bisoprolol OR ICI-118551) AND asthma','salbutamol AND (reversal OR antagonist OR blockade)','(albuterol OR salbutamol) AND (ED OR emergency) AND placebo AND asthma']
qs={f'ct{i}':('https://clinicaltrials.gov/api/v2/studies',{'query.term':q,'pageSize':100,'fields':'NCTId,BriefTitle,OutcomeMeasureTitle,HasResults'}) for i,q in enumerate(ct)}
for i,q in enumerate(['ADRB1[All Fields] AND Tox21[SourceName]','("beta1" OR "beta-1" OR ADRB1) AND (cAMP OR agonist) AND (Tox21 OR NCATS OR NCGC)','ADRB1[All Fields] AND (cAMP OR agonist)']): qs[f'p{i}']=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'pcassay','term':q,'retmax':150,'retmode':'json'})
for a in ['NCT06433908','NCT01747629','NCT01196377','NCT00585039','NCT00410150','NCT02566902']:
 qs[a]=(f'https://clinicaltrials.gov/api/v2/studies/{a}',{})
def f(x):
 k,(u,a)=x
 try:
  r=requests.get(u,params=a,timeout=25); print(k,r.status_code,len(r.content),flush=True)
  if not r.ok: return
  j=r.json(); (p/(k+'.json')).write_bytes(r.content)
  if k.startswith('ct'): return k,[s['protocolSection']['identificationModule'] for s in j['studies'] if s.get('hasResults')]
  if k.startswith('p'): return k,j['esearchresult']['idlist']
 except Exception as e: print(k,e)
for x in concurrent.futures.ThreadPoolExecutor().map(f,qs.items()):
 if x: print(x[0],*x[1],sep='\n')
