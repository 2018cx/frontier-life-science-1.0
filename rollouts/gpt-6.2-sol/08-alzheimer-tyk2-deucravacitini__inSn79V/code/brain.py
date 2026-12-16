from pathlib import Path
import h5py, numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

sets={
 'ISG_I':'IFI6 IFI27 IFI44 IFI44L IFIT1 IFIT2 IFIT3 ISG15 MX1 MX2 OAS1 OAS2 OAS3 OASL RSAD2 USP18'.split(),
 'IFNG_like':'CIITA CXCL9 GBP1 GBP2 HLA-DRA HLA-DPA1 HLA-DPB1 IRF1'.split(),
 'NFkB_like':'NFKBIA TNFAIP3 NFKBIZ ICAM1 RELB BIRC3'.split(),
}
solo='TYK2 JAK1 IFNAR1 IFNAR2 STAT1 STAT2 IRF9'.split()
gs=sorted(set(solo+sum(sets.values(),[])))
fields={'Donor ID':'id','Number of nuclei':'nuclei','Brain Region':'region','Supertype':'cell','LATE':'late_stage','Overall AD neuropathological Change':'adnc','Braak':'braak','Thal':'thal','CERAD score':'cerad','Age at Death':'age','Sex':'sex','PMI':'pmi','RIN':'rin','method':'tech','Severely Affected Donor':'severe','Highest Lewy Body Disease':'lb'}

def column(d):
 if isinstance(d,h5py.Group):
  val=np.append(d['categories'].asstr()[:],np.nan); return val[d['codes'][:]]
 return d.asstr()[:] if d.dtype.kind in 'SO' else d[:]

def load(name):
 with h5py.File(f'data/{name}.h5ad') as f:
  obs=pd.DataFrame({short:column(f['obs'][source]) for source,short in fields.items()}); assert not obs.id.isna().any()
  gene=pd.Index(f['var/index'].asstr()[:]); assert all(g in gene for g in gs)
  ix=np.array([gene.get_loc(g) for g in gs]); o=ix.argsort()
  obs[gs]=f['X'][:,ix[o]][:,o.argsort()]
  obs['depth']=np.concatenate([f['X'][i:i+128].sum(1) for i in range(0,len(obs),128)])
  print(name,'object',f['X'].shape,'donors',obs.id.nunique(),'nuclei',obs.nuclei.sum(),'fractional targeted values',np.count_nonzero(obs[gs].to_numpy()%1),'count per nucleus pct',np.percentile(obs.depth/obs.nuclei,[0,25,50,75,100]).astype(int))
 return obs

# Counts are pooled over available libraries of a donor in one region and named cell class.
# Outcomes are log2 CPM with a pseudocount of 1 CPM, and scores are means of gene-wise standardized outcomes.
def generate(d,mask):
 d=d.loc[mask].copy(); gr=d.groupby(['region','id'],sort=True,observed=True)
 stable=['late_stage','adnc','braak','thal','cerad','age','sex','pmi','rin','lb','severe']
 for x in stable:
  if x not in ['rin','pmi']: assert gr[x].nunique().max()==1,x
 meta=gr[stable].first().reset_index()
 sums=gr[['nuclei','depth']+gs].sum().reset_index()
 d=meta.merge(sums,on=['region','id']); d=d.loc[(d.nuclei>=30) & (d.depth>0) & d.late_stage.isin(['Not Identified','LATE Stage 1','LATE Stage 2','LATE Stage 3'])].copy()
 d['stage']=d.late_stage.map({'Not Identified':0,'LATE Stage 1':1,'LATE Stage 2':2,'LATE Stage 3':3})
 d['late']=(d.stage>0).astype(int); d['ad']=d.adnc.isin(['Intermediate','High']).astype(int)
 for g in gs: d[g]=np.log2(d[g]*1e6/d.depth+1)
 for s, genes in sets.items():
  vals=d.groupby('region')[genes].transform(lambda v:(v-v.mean())/v.std(ddof=1))
  d[s]=vals.mean(axis=1)
 d['ISG_minus_IFNG']=d.ISG_I-d.IFNG_like
 return d

models=[]
expr=[]
base='age + C(sex) + pmi + rin'
ys=list(sets)+['ISG_minus_IFNG','TYK2']
def model(label,y,dat,rhs,term,plan):
 try:
  mod=smf.ols(y+' ~ '+rhs, data=dat,missing='drop'); fit=mod.fit(cov_type='HC3',use_t=True)
  if np.linalg.matrix_rank(mod.exog)<len(fit.params) or fit.df_resid<5 or fit.get_influence().hat_matrix_diag.max()>=0.9999: return
  ci=fit.conf_int().loc[term]; models.append((label,plan,y,int(fit.nobs),fit.params[term],*ci,fit.pvalues[term]))
 except (ValueError, KeyError, IndexError): return

for name in ['Immune','Sub-CA1','Astrocyte']:
 if not Path(f'data/{name}.h5ad').exists(): continue
 d=load(name); main=d.cell.str.startswith('Micro-PVM') if name=='Immune' else d.cell.eq('CA1_1') if name=='Sub-CA1' else np.full(len(d),True)
 strata={name:main}
 if name=='Immune':
  strata['Micro-PVM_2']=d.cell.eq('Micro-PVM_2'); strata['Micro-PVM_singleome']=main & d.tech.eq('10Xv3.1')
 for group,mask in strata.items():
  data=generate(d,mask); data['group']=group; expr.append(data)
  for r in ['HIP','MTG','MEC','LEC','DFC']:
   regional=data.loc[data.region.eq(r)].copy(); label=f'{group}:{r}'
   if len(regional)<12: continue
   tab=pd.crosstab(regional.adnc,regional.late_stage)
   ada=regional.loc[regional.ad.eq(1)]; ct=ada.late.value_counts()
   print(label,len(regional),f'AD evaluable {len(ada)}',f'donor nuclei median {regional.nuclei.median():.0f}',f'age AD by LATE\n{ada.groupby("late").age.agg(["min","median","max"]).to_string()}\n{tab.to_string()}')
   if ct.get(0,0)<4 or ct.get(1,0)<4: continue
   for y in ys+(solo[1:] if group=='Immune' else []):
    model(label,y,ada,'late + C(adnc) + '+base,'late','within_AD')
    model(label,y,ada,'late + C(adnc)','late','minimal')
    model(label,y,ada,'late + C(braak) + C(thal) + '+base,'late','Braak_Thal')
    model(label,y,ada,'stage + C(adnc) + '+base,'stage','stage_trend')
    model(label,y,ada.loc[ada.stage.ne(1)],'late + C(adnc) + '+base,'late','stage2plus_vs0')
    model(label,y,ada.loc[ada.severe.eq('N')],'late + C(adnc) + '+base,'late','exclude_severe')
    no_late=regional.loc[regional.late.eq(0)]; model(label,y,no_late,'ad + '+base,'ad','AD_among_LATE_neg')
    if regional.groupby(['ad','late']).size().reindex(pd.MultiIndex.from_product([[0,1],[0,1]]),fill_value=0).min()>=4:
     model(label,y,regional,'ad*late + '+base,'ad:late','interaction')
    if group=='Immune' and r=='HIP' and y in ['ISG_I','TYK2']:
     for omit in ada.id:
      model(label,y,ada.loc[ada.id.ne(omit)],'late + C(adnc) + '+base,'late','omit_'+omit)

out=pd.DataFrame(models,columns=['stratum','model','outcome','n','beta','low','high','p'])
main=out.model.eq('within_AD') & out.outcome.isin(ys)
out['q_main']=np.nan
out.loc[main,'q_main']=multipletests(out.loc[main,'p'],method='fdr_bh')[1]
print('BH family (within-AD endpoints across reported strata):',main.sum())
out.to_csv('analysis/tables/brain_models.tsv',sep='\t',index=False,float_format='%.7g')
pd.concat(expr).to_csv('analysis/tables/brain_donor_expression.tsv',sep='\t',index=False,float_format='%.7g')
keep=(out.outcome.isin(['ISG_I','TYK2','ISG_minus_IFNG','IFNG_like','NFkB_like'])) & ~out.model.str.startswith('omit_')
print(out.loc[keep].round(3).to_string(index=False))
loo=out.loc[out.model.str.startswith('omit_')]; print('HIP immune leave-one-out ranges'); print(loo.groupby('outcome').beta.agg(['min','max']))
