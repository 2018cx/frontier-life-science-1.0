import requests,json,time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
p={'db':'clinvar','term':'MYH7[gene]','retmode':'json','retmax':10000}
ids=requests.get(base+'esearch.fcgi',params=p).json()['esearchresult']['idlist']; out=[]
for i in range(0,len(ids),100):
 for tr in range(5):
  q={'db':'clinvar','id':','.join(ids[i:i+100]),'retmode':'json','version':'2.0'}; x=requests.get(base+'esummary.fcgi',params=q)
  if x.status_code==200:
   try: out.append(x.json()); break
   except: pass
  time.sleep(1)
 print(i, x.status_code)
 time.sleep(.35)
json.dump(out,open('/app/analysis/clinvar_summaries.json','w')); print('chunks',len(out))
