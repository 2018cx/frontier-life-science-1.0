import requests,concurrent.futures,json,pathlib
p=pathlib.Path('data/raw')
qs={}
for k,q in {'muscle':'"airway smooth muscle" AND (contraction OR relaxation OR salbutamol OR isoproterenol)','lung':'("lung slices" OR bronchorelaxation OR "bronchial rings") AND (relaxation OR bronchoconstriction OR salbutamol)','adr':'(ADRB1 OR "beta1 adrenoceptor" OR "beta1 adrenergic receptor") AND (salbutamol OR albuterol OR cAMP)','asthma':'(salbutamol OR albuterol) AND (bronchodilation OR pharmacokinetics OR "bronchodilator response")'}.items(): qs[k]=('https://api.datacite.org/dois',{'query':q+' AND types.resourceTypeGeneral:Dataset','page[size]':100})
qs['pugs']=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'pcassay','term':'(ADRB1 OR "beta1 adrenergic receptor" OR "beta-1 adrenergic receptor") AND (Tox21 OR cAMP OR PubChem)','retmax':100,'retmode':'json'})
qs['ctpk']=('https://clinicaltrials.gov/api/v2/studies',{'query.term':'(salbutamol OR albuterol) AND pharmacokinetic AND AREA[HasResults]true','pageSize':100,'fields':'NCTId,BriefTitle,OutcomeMeasureTitle'})
qs['ctblock']=('https://clinicaltrials.gov/api/v2/studies',{'query.term':'(salbutamol OR albuterol) AND (propranolol OR ICI-118551 OR beta-blocker) AND AREA[HasResults]true','pageSize':100,'fields':'NCTId,BriefTitle,OutcomeMeasureTitle'})
qs['ctacute']=('https://clinicaltrials.gov/api/v2/studies',{'query.term':'(albuterol OR salbutamol) AND ("acute asthma" OR "acute bronchospasm") AND AREA[HasResults]true','pageSize':100,'fields':'NCTId,BriefTitle,OutcomeMeasureTitle'})
def f(x):
 k,(u,a)=x
 try:
  r=requests.get(u,params=a,timeout=15); print(k,r.status_code,len(r.content),flush=True)
  if not r.ok: return
  j=r.json(); (p/('search_'+k)).write_bytes(r.content)
  if k.startswith('ct'): out=[s['protocolSection']['identificationModule'] for s in j['studies']]
  elif k=='pugs': out=j['esearchresult']['idlist']
  else: out=[(z['id'],z['attributes']['titles'][0]['title']) for z in j['data'] if not z['id'].startswith(('10.2210','10.5452'))]
  return (k,out)
 except Exception as e: print(k,e)
for x in concurrent.futures.ThreadPoolExecutor().map(f,qs.items()):
 if x: print(x[0],*x[1],sep='\n')
