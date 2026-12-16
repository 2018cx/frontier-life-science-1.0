import pandas as pd,numpy as np,sqlite3,glob,re
from scipy import stats
base='/app/analysis'; d=pd.read_csv(base+'/geo/GSE89216_tables.tsv',sep='\t',low_memory=False)
d['ID_REF']=d.ID_REF.astype(str); d['VALUE']=pd.to_numeric(d.VALUE,errors='coerce')
f=glob.glob(base+'/hugene20/**/hugene20sttranscriptcluster.sqlite',recursive=True)[0]; c=sqlite3.connect(f)
genes={'ERBB2':'2064','ERBB3':'2065','PIK3CA':'5290','AKT1':'207','MAPK1':'5594','PTEN':'5728','MKI67':'4288','CCNE2':'9134','CDKN1A':'1026','CDKN1B':'1027','PCNA':'5111','CCNB1':'891','MYC':'4609','BCL2':'596','BAX':'581','CASP3':'836','FAS':'355','GZMB':'3002','CDK1':'983','TOP2A':'7153','BIRC5':'332','MCM2':'4171','MCM6':'4175','E2F1':'1869'}
rows=[]
for g,e in genes.items():
 pr=[x[0] for x in c.execute('select probe_id from probes where gene_id=?',(e,)).fetchall()]
 x=d[d.ID_REF.isin(pr)].copy(); x['gene']=g
 rows.append(x)
x=pd.concat(rows,ignore_index=True)
# metadata parse title
x['state']=np.where(x.title.str.contains('sensitive'),'sensitive','resistant'); x['treatment']=np.where(x.title.str.contains('trastuzumab-treated'),'trastuzumab','control')
# average probes per gene/sample
g=x.groupby(['gsm','title','state','treatment','gene'],as_index=False).VALUE.mean()
g.to_csv(base+'/gse89216_gene_values.tsv',sep='\t',index=False)
print('samples',g.gsm.nunique(),'genes',g.gene.nunique()); print(g.groupby(['state','treatment']).gsm.nunique())
# effects
out=[]
for gene,gg in g.groupby('gene'):
 piv=gg.pivot_table(index=['state','treatment'],values='VALUE',aggfunc='mean')
 sens=gg[gg.state=='sensitive']; res=gg[gg.state=='resistant']
 def eff(z): return z[z.treatment=='trastuzumab'].VALUE.mean()-z[z.treatment=='control'].VALUE.mean()
 es=eff(sens); er=eff(res)
 # exact permutation of 4 values within each state: two treated/two control, 6 assignments
 def perm_p(z):
  vals=z.VALUE.to_numpy(); tr=(z.treatment=='trastuzumab').to_numpy(); obs=vals[tr].mean()-vals[~tr].mean(); cnt=0; tot=0
  from itertools import combinations
  for idx in combinations(range(len(vals)),tr.sum()):
   mask=np.zeros(len(vals),bool); mask[list(idx)]=True; diff=vals[mask].mean()-vals[~mask].mean(); tot+=1; cnt+=abs(diff)>=abs(obs)-1e-12
  return cnt/tot
 out.append({'gene':gene,'sensitive_control_mean':sens[sens.treatment=='control'].VALUE.mean(),'sensitive_trastuzumab_mean':sens[sens.treatment=='trastuzumab'].VALUE.mean(),'sensitive_log2_effect':es,'sensitive_perm_p':perm_p(sens),'resistant_log2_effect':er,'resistant_perm_p':perm_p(res),'interaction':es-er})
o=pd.DataFrame(out).sort_values('sensitive_log2_effect')
print(o.to_string(index=False))
o.to_csv(base+'/gse89216_effects.tsv',sep='\t',index=False)
