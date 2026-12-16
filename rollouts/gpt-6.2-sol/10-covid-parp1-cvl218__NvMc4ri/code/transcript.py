from pathlib import Path
from itertools import combinations
import re,gzip
import numpy as np,pandas as pd
from scipy.stats import pearsonr
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

raw=Path('data/raw'); out=Path('analysis/tables')
panels={
'PARP1':['PARP1'],
'PAR_turnover':['PARP2','TNKS','TNKS2','PARG','ADPRHL2'],
'IFN_PARPs':['PARP9','PARP10','PARP12','PARP14'],
'IFN':['IFI6','IFIT1','IFIT3','ISG15','MX1','OAS1','RSAD2'],
'inflammation':['CCL2','CXCL8','CXCL10','IL1B','IL6','NFKBIA','TNF'],
'parthanatos_components':['AIFM1','MIF'],
'apoptosis_components':['BAX','BAK1','CASP3','CASP7','PMAIP1'],
}
comp_markers={'neutrophils':['FCGR3B','CEACAM8','CSF3R'],'T_cells':['CD3D','CD3E','TRAC'],'monocytes':['CD14','LST1','MS4A7'],'B_cells':['MS4A1','CD79A','CD79B']}
genes=list(dict.fromkeys(sum(panels.values(),[])))

def soft(acc):
 ret=[]
 for line in gzip.open(raw/(acc+'.soft.gz'),'rt'):
  line=line.rstrip('\n')
  if line.startswith('^SAMPLE = '): ret.append({'gsm':line.split(' = ')[1]})
  if not ret: continue
  if line.startswith('!Sample_title = '):ret[-1]['title']=line.split(' = ',1)[1]
  if line.startswith('!Sample_characteristics_ch1 = ') and ': ' in line:
   k,v=line.split(' = ',1)[1].split(': ',1);ret[-1][k.lower()]=v
  if line.startswith('!Sample_description = '):
   desc=line.split(' = ',1)[1]
   if re.fullmatch(r'N?C\d+',desc):ret[-1]['key']=desc
 return pd.DataFrame(ret)

def panel(expr,groups,threshold=1):
 # Log-expression input. Gene centering cancels from between-group differences.
 known={k:[g for g in gs if g in expr.index and (g=='PARP1' or (expr.loc[g]>=threshold).sum()>=2)] for k,gs in groups.items()}
 score=pd.DataFrame({k:expr.loc[gs].mean() for k,gs in known.items() if gs})
 return score,known

def lognorm(x):
 eligible=x[(x>0).all(axis=1)]
 sf=np.exp((np.log(eligible).sub(np.log(eligible).mean(axis=1),axis=0)).median(axis=0))
 return np.log2(x.div(sf,axis=1)+0.5)

def cultures():
 x=pd.read_csv(raw/'GSE147507_counts.tsv.gz',sep='\t',index_col=0).groupby(level=0).sum()
 m=soft('GSE147507').set_index('title'); assert x.columns.isin(m.index).all()
 contrasts=[(i,'SARS-CoV-2','Mock') for i in [1,2,5,6,7,16]]+[(16,'SARS-CoV-2_Rux','SARS-CoV-2'),(8,'RSV','Mock'),(8,'HPIV3','Mock'),(9,'IAV','Mock'),(9,'IFNB_12h','Mock')]
 de=[]; ptab=[]
 for i,a,b in contrasts:
  s1=x.columns[x.columns.str.match(fr'Series{i}_[^_]+_{re.escape(a)}_\d+$')]; s0=x.columns[x.columns.str.match(fr'Series{i}_[^_]+_{re.escape(b)}_\d+$')]
  assert min(len(s1),len(s0))>=2
  ix=list(s0)+list(s1); counts=x[ix]; meta=pd.DataFrame({'treatment':['reference']*len(s0)+['exposed']*len(s1)},index=ix)
  keep=counts.ge(10).sum(axis=1)>=2
  dds=DeseqDataSet(counts=counts.loc[keep].T,metadata=meta,design='~ treatment',refit_cooks=False,quiet=True,n_cpus=1)
  dds.deseq2(); ds=DeseqStats(dds,contrast=['treatment','exposed','reference'],quiet=True,n_cpus=1); ds.summary()
  tab=ds.results_df.reindex(genes).copy(); tab['gene']=tab.index; tab['series']=i; tab['comparison']=a+' vs '+b; de.append(tab)
  z=np.log2(dds.layers['normed_counts'].T+0.5); z=pd.DataFrame(z,index=dds.var_names,columns=ix)
  scores,used=panel(z,panels)
  ad=scores.loc[s1].mean()-scores.loc[s0].mean(); perm=[]
  for a_idx in combinations(range(len(ix)),len(s1)):
   b_idx=list(set(range(len(ix)))-set(a_idx)); perm.append((scores.iloc[list(a_idx)].mean()-scores.iloc[b_idx].mean()).abs())
  p=(pd.DataFrame(perm)>=ad.abs()-1e-10).mean()
  for k in ad.index:ptab.append((i,a,b,len(s1),len(s0),k,ad[k],p[k],','.join(used[k])))
 de=pd.concat(de); de.to_csv(out/'culture_gene_deseq.tsv',sep='\t',index=False)
 ptab=pd.DataFrame(ptab,columns='series exposed reference n1 n0 endpoint difference exact_p genes'.split()); ptab.to_csv(out/'culture_panels.tsv',sep='\t',index=False)
 print('Culture PARP1 DESeq2:'); print(de[de.gene=='PARP1'][['series','comparison','log2FoldChange','lfcSE','pvalue','padj']].to_string(index=False))
 print('Culture panel log2 differences:'); print(ptab.pivot(index=['series','exposed','reference'],columns='endpoint',values='difference').round(3).to_string())
 print('Culture panel exact Ps:');print(ptab.pivot(index=['series','exposed','reference'],columns='endpoint',values='exact_p').round(3).to_string())

def patient():
 fits=[]; cross=[]
 def estimate(scores,meta,term,model,label):
  df=meta.join(scores).copy(); print(label,'group sizes, before model:',df[term].value_counts(dropna=False).to_dict())
  for g in panels:
   fit=smf.ols(f'{g} ~ {model}',df).fit(cov_type='HC3',use_t=True)
   lo,hi=fit.conf_int().loc[term]; fits.append((label,g,int(fit.nobs),fit.params[term],lo,hi,fit.pvalues[term]))
 def cor(scores,meta,model,label):
  df=meta.join(scores); keep=[]
  for k in ['IFN','inflammation','IFN_PARPs']:
   d=df[['PARP1',k]+model.split(' + ')].dropna(); a=smf.ols(f'PARP1 ~ {model}',d).fit(); b=smf.ols(f'{k} ~ {model}',d).fit()
   r=pearsonr(a.resid,b.resid).statistic
   from scipy.stats import t
   dof=b.df_resid-1; p=2*t.sf(abs(r)*np.sqrt(dof/(1-r*r)),dof); cross.append((label,k,len(d),r,p))
 a='GSE157103'; m=soft(a).set_index('key'); x=pd.read_csv(raw/(a+'_tpm.tsv.gz'),sep='\t',index_col=0).groupby(level=0).sum()
 assert x.columns.isin(m.index).all() and m.index.is_unique
 x=x.rename(index={'ADPRS':'ADPRHL2'})
 m=m.loc[x.columns].copy(); m['covid']=(m['disease state']=='COVID-19').astype(int); m['icu']=m.icu.map({'yes':1,'no':0}); m['age']=pd.to_numeric(m['age (years)'],errors='coerce'); m['charlson']=pd.to_numeric(m['charlson score'],errors='coerce')
 scores, used=panel(np.log2(x+0.5),panels|comp_markers); print(a,'panel membership:',used)
 print(a,'COVID by ICU:',pd.crosstab(m.covid,m.icu).to_dict())
 clinical=m[['icu','age','sex','charlson','covid']]; covid=clinical[clinical.covid==1]
 estimate(scores,clinical,'covid','covid + age + C(sex) + icu',a+' case status')
 estimate(scores,covid,'icu','icu + age + C(sex)',a+' severity')
 estimate(scores,covid,'icu','icu + age + C(sex) + charlson + neutrophils + T_cells + monocytes + B_cells',a+' severity composition sensitivity')
 cor(scores,covid,'icu + age',a+' adjusted within COVID')
 a='GSE152418'; m=soft(a).set_index('title'); x=pd.read_csv(raw/(a+'_counts.txt.gz'),sep='\t',index_col=0)
 attr=pd.read_csv(raw/'gencode_attr.tsv.gz',sep='\t',header=None,dtype=str,usecols=[0,1],names=['id','symbol']).drop_duplicates(); attr['id']=attr.id.str.split('.').str[0]
 attr=attr.drop_duplicates(); attr=attr[~attr.id.duplicated(keep=False)]; mp=attr.set_index('id').symbol.replace({'ADPRS':'ADPRHL2'})
 assert x.columns.isin(m.index).all(); m=m.loc[x.columns].copy(); m['days']=pd.to_numeric(m.days_post_symptom_onset,errors='coerce')
 m['donor']=m.index.str.extract(r'^S\d+_([A-Za-z]+\d+|\d+)',expand=False).str.lower(); assert m.donor.notna().all()
 m.loc[m.severity=='Healthy','donor']=m.index[m.severity=='Healthy']
 print(a,'repeat donors',m.loc[m.donor.duplicated(keep=False),['donor','days','severity']].to_string())
 m=m[m.severity!='Convalescent'].sort_values('days').drop_duplicates('donor'); m['covid']=(m.severity!='Healthy').astype(int)
 covid=m[m.covid==1].copy(); print(a,'retained severity',m.severity.value_counts().to_dict())
 base=lognorm(x[m.index]); sel=mp[mp.isin(genes+sum(comp_markers.values(),[]))]; assert not sel[sel.index.isin(x.index)].duplicated().any(); base=base.rename(index=sel)
 scores,used=panel(base,panels|comp_markers); print(a,'panel membership:',used)
 estimate(scores,m,'covid','covid + C(gender)',a+' case status')
 covid['sev']=covid.severity.isin(['Severe','ICU']).astype(int)
 estimate(scores,covid,'sev','sev + days + C(gender)',a+' severity')
 cor(scores,covid,'sev + days',a+' adjusted within COVID')
 f=pd.DataFrame(fits,columns='model endpoint n coef lo hi p'.split()); f['q']=f.groupby('model').p.transform(lambda s:multipletests(s,method='fdr_bh')[1]); f.to_csv(out/'patient_models.tsv',sep='\t',index=False); print(f.round(4).to_string(index=False))
 c=pd.DataFrame(cross,columns='model endpoint n partial_r p'.split()); c['q']=c.groupby('model').p.transform(lambda s:multipletests(s,method='fdr_bh')[1]);c.to_csv(out/'patient_correlations.tsv',sep='\t',index=False);print(c.round(4).to_string(index=False))
if __name__=='__main__':
 import sys
 if 'culture' in sys.argv:cultures()
 if 'patient' in sys.argv:patient()
