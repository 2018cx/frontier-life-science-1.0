import requests, concurrent.futures, json
from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact, binomtest
root=Path('/app/data/raw'); out=Path('/app/analysis/tables')
base='https://www.cbioportal.org/api/molecular-profiles/skcm_tcga_pan_can_atlas_2018_mutations/mutations'
def get(kv):
 g,e=kv;p=root/(g.lower()+'.json')
 if not p.exists():
  r=requests.get(base,params=dict(sampleListId='skcm_tcga_pan_can_atlas_2018_sequenced',entrezGeneId=e,projection='DETAILED',pageSize=10000));r.raise_for_status();p.write_bytes(r.content)
 return g,pd.DataFrame(json.loads(p.read_text()))
with concurrent.futures.ThreadPoolExecutor() as ex:d=dict(ex.map(get,{'BRAF':673,'NRAS':4893,'KRAS':3845,'HRAS':3265,'NF1':4763}.items()))
s=pd.read_csv(root/'data_clinical_sample.txt',sep='\t',comment='#'); seq=set(json.loads((root/'samples.json').read_text()));s=s[s.SAMPLE_ID.isin(seq)].copy(); print('sequenced list',len(seq),'matched sample metadata',len(s),s.ONCOTREE_CODE.value_counts().to_dict(),s.SAMPLE_TYPE.value_counts().to_dict())
b=d['BRAF'];print('BRAF all mutation records',len(b),'mutation types',b.mutationType.value_counts().to_dict(),'600E counts by variant',b[b.proteinChange.eq('V600E')][['referenceAllele','variantAllele']].value_counts().to_dict());print('frequent BRAF changes',b.proteinChange.value_counts().head(12).to_dict())
for g,m in d.items(): print(g,len(m),m.proteinChange.value_counts().head(6).to_dict())
s=s[s.ONCOTREE_CODE.eq('SKCM')];print('cut melanoma before patient collapse',len(s),s.PATIENT_ID.nunique());s['prefer']=s.SAMPLE_TYPE.ne('Primary');s=s.sort_values(['prefer','SAMPLE_ID']).drop_duplicates('PATIENT_ID')
filters={'V600E':b.proteinChange.eq('V600E'),'BRAF_other':b.proteinChange.ne('V600E')}
for nm,mask in filters.items():s[nm]=s.SAMPLE_ID.isin(b[mask].sampleId)
for g in ['NRAS','KRAS','HRAS']:
 m=d[g];s[g+'_hot']=s.SAMPLE_ID.isin(m[m.proteinChange.fillna('').str.fullmatch(r'(?:Q61|G12|G13)[A-Z]')].sampleId)
m=d['NF1'];s['NF1_trunc']=s.SAMPLE_ID.isin(m[m.mutationType.isin(['Nonsense_Mutation','Frame_Shift_Ins','Frame_Shift_Del','Splice_Site'])].sampleId)
s['RAS_hot']=s[['NRAS_hot','KRAS_hot','HRAS_hot']].any(axis=1)
for name,sub in [('all',s),*s.groupby('SAMPLE_TYPE')]:
 k=int(sub.V600E.sum()); n=len(sub); print(name,k,n,'CI',binomtest(k,n).proportion_ci())
for col in ['NRAS_hot','RAS_hot','NF1_trunc']:
 t=pd.crosstab(s.V600E,s[col]).reindex(index=[True,False],columns=[True,False],fill_value=0);print(col,t.to_numpy().tolist(),'Fisher less',fisher_exact(t,alternative='less'))
# Sensitivity: within sample type and mutation burden halves, exact conditional overlap null.
from scipy.stats import hypergeom
import numpy as np
s['TMB_half']=pd.to_numeric(s.TMB_NONSYNONYMOUS,errors='coerce').apply(lambda a: 'missing' if pd.isna(a) else ('low' if a<=pd.to_numeric(s.TMB_NONSYNONYMOUS,errors='coerce').median() else 'high'))
for col in ['RAS_hot','NF1_trunc']:
 dist=np.array([1.]);obs=0
 for _,g in s.groupby(['SAMPLE_TYPE','TMB_half']):
  N=len(g);K=g[col].sum();n=g.V600E.sum();obs+=int((g[col]&g.V600E).sum());dist=np.convolve(dist,hypergeom.pmf(np.arange(min(K,n)+1),N,K,n))
 print(col,'stratified overlap actual',obs,'expected',dist@np.arange(len(dist)),'lower-tail p',dist[:obs+1].sum())
s[['PATIENT_ID','SAMPLE_ID','SAMPLE_TYPE','TMB_half','V600E','BRAF_other','RAS_hot','NRAS_hot','NF1_trunc']].to_csv(out/'tcga_sample_calls.csv',index=False)
