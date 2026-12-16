import pandas as pd,numpy as np
from scipy import stats
from pathlib import Path
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
T=Path('/app/analysis/tables');
mat=['MMP3','MMP13','ADAMTS4','ADAMTS5']; matrix=['ACAN','COL2A1','SOX9']; immune=['PTPRC','LST1','TYROBP','FCER1G','CD68']; named=['CTSS']+mat+matrix+immune+['CTSB','CTSK','CTSL','RPLP0','PPIA','TBP','COL1A1','IL6','CXCL8','HLA-DRA']
def summ(v):
 v=np.asarray(v,float);n=len(v)
 if n<2:return dict(n=n,diff=np.mean(v) if n else np.nan,lo=np.nan,hi=np.nan,npos=int(sum(v>0)),p=np.nan)
 c=stats.ttest_1samp(v,0);return dict(n=n,diff=v.mean(),lo=c.confidence_interval().low,hi=c.confidence_interval().high,npos=int(sum(v>0)),p=c.pvalue)
def analyze(m,name):
 keys=['sample','ID','celltype','trait','group']; gg=[g for g in named if g in m and m[g].notna().any()]; m['one']=1; m['ctsspos']=m.CTSS.gt(0); m['chondro_marker']=m[[g for g in (matrix+["COL9A2","COL11A1"]) if g in m]].gt(0).any(axis=1); m['immune_marker']=m[[g for g in ['PTPRC','LST1'] if g in m]].gt(0).any(axis=1); m['ctss_chon']=m.ctsspos&m.chondro_marker;m['ctss_imm']=m.ctsspos&m.immune_marker; joined=m.groupby(keys,observed=True)[gg+['lib','one','ctsspos','ctss_chon','ctss_imm']].sum(); print(name, 'cells',len(m),'CTSS positive',sum(m.ctsspos),'of those chondro marker',sum(m.ctss_chon),'PTPRC or available LST1',sum(m.ctss_imm)); print('cell count/depth',m.lib.describe().to_dict());
 def cp(x):return np.log2(1+x[gg].div(x.lib,axis=0)*1e6)
 o=joined.reset_index(); o['donor']=np.where(o.trait=='Control',o.ID,o['sample']); o.to_csv(T/f'{name}_pseudobulk_counts.tsv',sep='\t',index=False)
 u=o.groupby(['donor','celltype','trait'],observed=True)[gg+['lib','one','ctsspos']].sum().reset_index();u=u.join(cp(u).add_suffix('_log')); u['detect']=u.ctsspos/u.one; b=u[u.one>=10].copy(); print(name,'donor groups >=10 cells',b.groupby(['trait','celltype'])[['one','CTSS_log','detect']].agg({'one':['count','sum'],'CTSS_log':'median','detect':'median'}).to_string()); e=[]
 p=b[b.trait.eq('OA')].pivot(index='donor',columns='celltype',values='CTSS_log');
 for k in p:
  if k=='HomC':continue
  e.append(dict(contrast=f'{k}-HomC in OA',**summ((p[k]-p.HomC).dropna())))
 if o.trait.eq('Control').any():
  for k in b.celltype.unique():
   c=b[b.celltype.eq(k)]; a=c.loc[c.trait.eq('OA'),'CTSS_log'];z=c.loc[c.trait.eq('Control'),'CTSS_log'];
   if len(a)>1 and len(z)>1:
    v=stats.ttest_ind(a,z,equal_var=False); e.append(dict(contrast=f'{k} OA-Control',n=f'{len(a)}+{len(z)}',diff=a.mean()-z.mean(),lo=v.confidence_interval().low,hi=v.confidence_interval().high,npos=np.nan,p=v.pvalue))
  all_donor=o.groupby(['donor','trait'],observed=True)[gg+['lib','one','ctsspos']].sum().reset_index();all_donor=all_donor.join(cp(all_donor).add_suffix('_log'));print('all chondrocytes by donor',all_donor[['donor','trait','one','CTSS_log']].to_string(index=False));
  a=all_donor.loc[all_donor.trait=='OA','CTSS_log'];z=all_donor.loc[all_donor.trait=='Control','CTSS_log']; v=stats.ttest_ind(a,z,equal_var=False); print('OA versus Control overall Welch log2CPM diff',a.mean()-z.mean(),v.confidence_interval(),v.pvalue)
  o=o[o.one>=10].join(cp(o[o.one>=10]).add_suffix('_log')); pv=o[o.trait.eq('OA')].pivot(index=['donor','celltype'],columns='group',values='CTSS_log');
  for k,v in (pv.WB-pv.NWB).dropna().groupby('celltype'):
   e.append(dict(contrast=f'{k} OA WB-NWB paired',**summ(v)))
  a=o.groupby(['donor','group','trait'],observed=True)[gg+['lib','one','ctsspos']].sum().reset_index(); a=a.join(cp(a).add_suffix('_log')); v=a[a.trait.eq('OA')].pivot(index='donor',columns='group',values='CTSS_log'); print('WB vs NWB overall paired',summ(v.WB-v.NWB)); print('WB vs NWB marker',a.loc[a.trait.eq('OA'),['donor','group','CTSS_log']].to_string(index=False))
 r=pd.DataFrame(e); ii=r.p.notna();r.loc[ii,'BH_q']=multipletests(r.loc[ii,'p'],method='fdr_bh')[1];r.to_csv(T/f'{name}_ctss_contrasts.tsv',sep='\t',index=False); print(r.to_string(index=False,float_format='%.4g'))
 # A fixed-effect association controls donor and annotation; cluster-robust t intervals use independent donors.
 b=b[b.trait=='OA'].copy(); print(name,'state mean log-CPM positions for marker checks');print(b.groupby('celltype')[[g+'_log' for g in ['CTSS']+mat+matrix+immune if g in gg]].median().round(2).to_string());
 b['ctss']=b.CTSS_log; rows=[]
 for g in mat+matrix+immune:
  if g not in gg:continue
  b['y']=b[g+'_log']; z=smf.ols('y ~ ctss+C(donor)+C(celltype)',b).fit(cov_type='cluster',cov_kwds={'groups':b.donor},use_t=True);lo,hi=z.conf_int().loc['ctss'];rows.append(dict(gene=g,n=len(b),beta=z.params['ctss'],lo=lo,hi=hi,p=z.pvalues['ctss']))
 z=pd.DataFrame(rows); z['q']=multipletests(z.p,method='fdr_bh')[1];z.to_csv(T/f'{name}_state_associations.tsv',sep='\t',index=False);print('donor + state fixed effects; cluster SE by donor');print(z.to_string(index=False,float_format='%.4g'))
