import csv,gzip,pathlib
import numpy as np,pandas as pd
from scipy import stats
P=pathlib.Path('/app/data/raw');T=pathlib.Path('/app/analysis/tables')
def load(study,counts):
 with gzip.open(P/(study+'.matrix.gz'),'rt') as f:
  attrs=[r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ['!Sample_title','!Sample_characteristics_ch1']]
 ids=[s.replace(':','_').split('_')[0] for s in attrs[0]]; meta=pd.DataFrame(index=ids)
 for field in attrs[1:]:meta[field[0].split(': ')[0]]=[s.split(': ',1)[1] for s in field]
 d=pd.read_csv(P/(counts+'.txt.gz'),sep='\t',index_col=0);d.columns=[s.split('.')[2] for s in d.columns];d.index=d.index.astype(str)
 assert len(set(ids))==len(ids) and set(ids).issubset(d.columns) and d.columns.is_unique,(study,set(ids)-set(d.columns),set(d.columns)-set(ids))
 y=np.log2(d.div(d.sum(),axis=1)*1_000_000+.5)
 return y.loc[:,meta.index],meta

def test(a,b):
 r=stats.ttest_ind(a,b,equal_var=False); z=r.confidence_interval();return (len(a),len(b),float(a.mean()-b.mean()),float(z.low),float(z.high),float(r.pvalue))

def main():
 from pathlib import Path
 def run(study,cfile,t112):
  d,m=load(study,cfile)
  mouse={'Ccl11':'20292','Ccl24':'56221','Muc5ac':'17833','Postn':'50706','Clca1':'12722','Serpinb2':'18788','Il4ra':'16190','Actb':'11461','Gapdh':'14433','Ifit1':'15957','Mx1':'17857','Arg1':'11846','Retnla':'57262','Chil3':'12655'}
  d=d.reindex(mouse.values());d.index=list(mouse);print(study,'N',len(m),'missing genes',d.index[d.isna().all(axis=1)].tolist());d=d.dropna();d.loc['Type2 score']=d.loc[['Ccl11','Ccl24','Muc5ac','Postn','Arg1','Retnla','Chil3']].mean()
  out=[]
  for tr,sel,ctrl in t112(m):
   for g,y in d.iterrows():
    out.append((tr,g,*test(y[sel],y[ctrl])));
  df=pd.DataFrame(out,columns=['contrast','gene','n_treat','n_control','delta_log2CPM','low95','high95','p']);df.to_csv(T/(study+'.tsv'),sep='\t',index=False);print(df[df.gene.isin(['Type2 score','Ccl11','Muc5ac','Postn','Actb','Mx1'])].to_string(index=False))
 def chronic(m):
  assert set(m['hdm'][m.treatment.ne('None')])=={'HDM 19 weeks'}
  for tr in ['anti-IL4Ra+isotype','anti-IL-33+isotype','anti-IL-33+anti-IL4Ra']:yield (tr,m.treatment==tr,m.treatment=='isotype')
  yield ('HDM19wk isotype vs saline',m.treatment=='isotype',m.hdm=='Saline')
 def second(m):
  for tr,control in [('IL4Ra Ab','control hIgG'),('IL4 Ab','control hIgG'),('mIL13Ra2-Fc','control mIgG'),('control hIgG','Saline (no HDM)')]:
   # Match the sequenced 901 cohort for an unambiguous within-cohort contrast.
   keep=m.index.str.startswith('901');yield (tr,keep&(m.antibody==tr),keep&(m.antibody==control))
 run('GSE282861','GSE282861_counts_mm',chronic);run('GSE140900.mouse','GSE140900_counts_1',second)
if __name__=='__main__':main()
