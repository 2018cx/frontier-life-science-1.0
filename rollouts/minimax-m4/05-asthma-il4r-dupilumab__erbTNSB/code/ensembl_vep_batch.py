import sys,json,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
ids=sys.argv[2:];out=sys.argv[1];res={}
for i in range(0,len(ids),100):
 chunk=ids[i:i+100]
 for a in range(10):
  try:
   r=requests.post('https://rest.ensembl.org/vep/human/id',json={'ids':chunk},headers={'Content-Type':'application/json','Accept':'application/json'},params={'mane':1,'numbers':1,'hgvs':1},timeout=300)
   r.raise_for_status();x=r.json()
   for q in x: res[q['id']]=q
   print('batch',i,len(x),flush=True);break
  except Exception as e: print(type(e).__name__,str(e)[:200],flush=True);time.sleep(3+a*2)
json.dump(res,open(out,'w'),indent=1)
rows=[]
for rs,x in res.items():
 for tc in x.get('transcript_consequences',[]):
  if tc.get('gene_id')=='ENSG00000077238' or tc.get('gene_symbol')=='IL4R':
   rows.append({'variant':rs,'most_severe':x.get('most_severe_consequence'),'assembly':x.get('assembly_name'),'position':x.get('start'),
    'transcript':tc.get('transcript_id'),'consequences':','.join(tc.get('consequence_terms',[])),'exon':tc.get('exon'),'intron':tc.get('intron'),
    'protein_start':tc.get('protein_start'),'amino_acids':tc.get('amino_acids'),'codons':tc.get('codons'),'sift':tc.get('sift_prediction'),'polyphen':tc.get('polyphen_prediction'),
    'mane_select':tc.get('mane_select')})
import pandas as pd
pd.DataFrame(rows).to_csv('/app/analysis/tables/IL4R_lead_variants_VEP.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
