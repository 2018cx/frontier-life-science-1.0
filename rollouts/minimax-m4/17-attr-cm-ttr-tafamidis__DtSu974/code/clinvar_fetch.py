import sys,requests,json,time,os,urllib.parse
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
s=requests.Session()
r=s.get(base+'esearch.fcgi',params={'db':'clinvar','term':'TTR[gene]','retmax':10000,'retmode':'json'},timeout=60)
d=r.json()['esearchresult']; ids=d['idlist']; print('count',d['count'],'ids',len(ids)); open('/app/data/raw/clinvar_ttr_ids.txt','w').write('\n'.join(ids))
allsum={}
for j in range(0,len(ids),100):
 batch=ids[j:j+100]
 for attempt in range(5):
  rr=s.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=120)
  if rr.status_code==200:
   try:
    x=rr.json()['result']; allsum.update({k:v for k,v in x.items() if k!='uids'}); break
   except Exception as e: print('parse',e)
  time.sleep(1.5)
 print('batch',j,len(batch),rr.status_code,len(allsum)); time.sleep(0.5)
json.dump(allsum,open('/app/data/raw/clinvar_ttr_summaries.json','w'),indent=1)
print('saved',len(allsum))
