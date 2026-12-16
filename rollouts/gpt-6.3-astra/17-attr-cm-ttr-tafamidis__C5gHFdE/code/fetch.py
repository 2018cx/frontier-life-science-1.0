import requests,concurrent.futures as cf,os,sys
def get(kv):
 k,v=kv
 if os.path.exists(k):return
 try:
  r=requests.get(v,timeout=35);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:
   open(k,'wb').write(r.content);open('sources','a').write(k+' '+v+'\n')
 except Exception as e:print(e)
def run(d):list(cf.ThreadPoolExecutor(10).map(get,d.items()))
if __name__=='__main__':
 d={i:'https://files.rcsb.org/download/'+i for i in sys.argv[1:]}
 d.update({'seq':'https://rest.uniprot.org/uniprotkb/P02766.fasta','xref':'https://rest.uniprot.org/uniprotkb/P02766.json','drug.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/SDF','trials':'https://clinicaltrials.gov/api/v2/studies/NCT01994889','phase2':'https://clinicaltrials.gov/api/v2/studies/NCT00694161','silence':'https://clinicaltrials.gov/api/v2/studies/NCT04153149','trial3':'https://clinicaltrials.gov/api/v2/studies/NCT01435655'})
 run(d)
