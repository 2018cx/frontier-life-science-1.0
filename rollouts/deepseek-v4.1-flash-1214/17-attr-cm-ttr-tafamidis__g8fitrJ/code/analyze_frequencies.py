import sys,time,json,re
from pathlib import Path
import pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis');import net,requests
D=pd.read_csv('/app/analysis/clinvar_ttr_unique.tsv',sep='\t',dtype=str).fillna('')
plp_class={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
plp=D[D.classification.isin(plp_class)].copy()
rows=[]
rsids=sorted(set(('rs'+x.split(';')[0].removeprefix('rs')) for x in plp.dbsnp.fillna('') if x),key=lambda x:int(x[2:]))
s=requests.Session()
def get_batch(ids):
 for a in range(8):
  try:
   r=s.post('https://rest.ensembl.org/variation/human',params={'pops':'1'},json={'ids':ids},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=90);r.raise_for_status();return r.json()
  except Exception as e:
   print('retry batch',ids[0],type(e).__name__);time.sleep(1)
 return {}
allvar={}
for j in range(0,len(rsids),50):
 allvar.update(get_batch(rsids[j:j+50]));print('batch',j,flush=True);time.sleep(.3)
for i,r in plp.iterrows():
 rs=('rs'+r.dbsnp.split(';')[0].removeprefix('rs')) if r.dbsnp else ''
 x=allvar.get(rs) if rs else None
 pops=[] if x is None else [p for p in x.get('populations',[]) if p.get('population')=='gnomADe:ALL']
 # Match exact ClinVar alternate base(s) on the response; sequence left-alignment can differ for indels.
 exact=[p for p in pops if p.get('allele')==r.alt]
 alt_ac=sum(int(p.get('allele_count',0)) for p in exact) if exact else 0
 all_counts=[int(p.get('allele_count',0)) for p in pops if p.get('allele_count') is not None]
 an=sum(all_counts)
 af=alt_ac/an if an else np.nan
 rows.append({'variation_id':r.variation_id,'protein_change':r.protein_change,'cdna':r.cdna,'ref':r.ref,'alt':r.alt,'rsid':rs,'gnomad_ac_exact_alt':alt_ac,'gnomad_alleles_sum':an,'gnomad_af_exact_alt':af,'ensembl_match':False if x is None else x.get('mappings',[{}])[0].get('location','')==f"18:{r['pos']}-{r['pos']}",'traits':r.traits})
 if i%25==0: print(i,flush=True)
 time.sleep(.08)
F=pd.DataFrame(rows)
F.to_csv('/app/analysis/clinvar_plp_gnomad_frequencies.tsv',sep='\t',index=False)
valid=F[F.gnomad_alleles_sum>0]
print('P/LP variations',len(F),'queried exact allele',len(valid))
print('AF quantiles',valid.gnomad_af_exact_alt.quantile([0,.25,.5,.75,.9,.95,1]).to_dict())
for t in [1e-5,1e-4,1e-3,5e-3]:print('AF >',t,int((valid.gnomad_af_exact_alt>t).sum()))
print('absent',int((valid.gnomad_ac_exact_alt==0).sum()))
print('\nHighest')
print(valid.sort_values('gnomad_af_exact_alt',ascending=False)[['protein_change','cdna','rsid','gnomad_ac_exact_alt','gnomad_alleles_sum','gnomad_af_exact_alt']].head(15).to_string(index=False))
print('unique protein changes',F.protein_change.nunique())
