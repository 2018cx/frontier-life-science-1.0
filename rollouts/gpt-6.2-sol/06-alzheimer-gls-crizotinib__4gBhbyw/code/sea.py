import anndata as ad,numpy as np,pandas as pd,sys,pathlib
from bulk import sets,module,print_fit
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
raw=pathlib.Path('data/raw'); tab=pathlib.Path('analysis/tables')
reg=['MTG','DFC','MEC']
use=['Donor ID','Braak','Brain Region','Age at Death','Sex','PMI','RIN','Overall AD neuropathological Change','Supertype','Number of nuclei']
roman=dict(zip(['0','I','II','III','IV','V','VI'],range(7)))
notes=['GLS','GLS2']+sorted(set(sum(sets.values(),[])))

def prep(c):
 h=ad.read_h5ad(raw/(c+'.h5ad'),backed='r'); obs=h.obs.loc[:,use].copy(); obs['n']=obs['Number of nuclei']; obs['lib']=np.nan
 ids=h.var_names.get_indexer(notes); assert (ids>=0).all(); oi=np.argsort(ids)
 counts=np.zeros((h.n_obs,len(notes)))
 for i in range(0,h.n_obs,96):
  j=min(i+96,h.n_obs); x=h.X[i:j,:]; counts[i:j,oi]=x[:,ids[oi]]; obs.iloc[i:j,obs.columns.get_loc('lib')]=x.sum(1); assert np.all(x>=0) and np.all(x==np.round(x))
 obs[notes]=counts; print(c,h.shape,'donors',obs['Donor ID'].nunique(),'rows regions',obs['Brain Region'].value_counts().to_dict(),'total gene IDs',h.var.loc[['GLS','GLS2'],'gene_ids'].to_dict(),'lib quantiles',obs.lib.quantile([0,.5,1]).to_dict()); h.file.close()
 obs.to_csv(tab/(c+'_selected_counts.tsv'),sep='\t'); return obs

def collapse(obs,types=False):
 ks=['Donor ID','Brain Region']+(['Supertype'] if types else []); p=obs.groupby(ks,observed=True); d=p[['lib','n']+notes].sum().join(p[[a for a in use[2:-1] if a not in ks]+['Braak']].first()).reset_index()
 # Region-specific postmortem RNA integrity may vary across libraries; first observed value used.
 d=d.rename(columns={'Donor ID':'donor','Brain Region':'region','Age at Death':'age','Sex':'sex','PMI':'pmi','RIN':'rin'}); d['braak']=d.Braak.astype(str).str.split().str[-1].map(roman); d['adnc']=d['Overall AD neuropathological Change'].map({'Not AD':0,'Low':1,'Intermediate':2,'High':3}).astype(float); d=d[(d.n>=30)&(d.lib>0)].copy()
 for g in notes:d[g]=np.log2((d[g]+.5)/(d.lib+1)*1e6)
 d=d.merge(pd.read_csv(raw/'cps.csv').rename(columns={'Donor ID':'donor','Brain Region':'region'}),on=['donor','region'],how='left',validate='m:1')
 for s,v in sets.items():d[s]=module(d,v)
 return d

if __name__=='__main__':
 summary=[]
 for c in sys.argv[1:]:
  s=tab/(c+'_selected_counts.tsv'); obs=pd.read_csv(s,sep='\t',index_col=0) if s.exists() else prep(c); d=collapse(obs); assert not d.duplicated(['donor','region']).any();d.to_csv(tab/(c+'_donor_region.tsv'),sep='\t',index=False)
  print(c,'postfilter',d.groupby('region',observed=True).size().to_dict(),d.groupby('braak',observed=True).donor.nunique().to_dict());
  cv='age + C(sex) + pmi + rin'; focus=d[d.region.isin(reg)] if c!='CA2-4' else d.copy(); mod='C(region) + '+cv
  for stage in ['braak','adnc']:
   r=print_fit(c+' pooled GLS '+stage,focus,'GLS ~ '+stage+' + '+mod,stage,'donor'); ci=r.conf_int().loc[stage]; summary.append((c,stage,r.nobs,focus.donor.nunique(),r.params[stage],*ci,r.pvalues[stage]));
  for region,g in focus.groupby('region',observed=True):
   if len(g)>=20:print_fit(c+' '+region+' GLS',g,'GLS ~ braak + '+cv,'braak')
  # Compare local pathology within donor, after accounting for region differences.
  if c!='CA2-4':
   f=d[d.groupby('donor').region.transform('size')>1];print_fit(c+' donor FE GLS vs local pathology',f,'GLS ~ CPS_Local + C(donor) + C(region) + rin','CPS_Local','donor')
  if c=='Astrocyte':
   for score in ['Reactive','Uptake']:
    print_fit(c+' '+score+' vs Braak',focus,score+' ~ braak + '+mod,'braak','donor'); print_fit(c+' '+score+' vs GLS',focus,score+' ~ GLS + braak + '+mod,'GLS','donor')
   t=collapse(obs,True); t=t[t.region.isin(reg)]; print('Astro supertype qualifying rows',t.Supertype.value_counts().to_dict());
   # Common support within fine groups; donor is still the unit for standard errors.
   common=t.Supertype.value_counts(); t=t[t.Supertype.isin(common[common>=30].index)].copy();
   for s in ('GLS','Reactive','Uptake'):
    term='braak' if s=='GLS' else 'GLS'; extra='' if s=='GLS' else ' + GLS'; print_fit('Astro supertype-adjusted '+s,t,s+' ~ braak + '+mod+' + C(Supertype)'+extra,term,'donor')
  if c in ('CA2-4','L4-IT'):
   for s in ['NMDA','Vesicular']:
    print_fit(c+' '+s+' vs GLS',focus,s+' ~ GLS + braak + '+mod,'GLS','donor')
 out=pd.DataFrame(summary,columns=['class','stage','rows','donors_eligible','beta','low','high','p']); out['q']=out.groupby('stage').p.transform(lambda x:multipletests(x,method='fdr_bh')[1]);print(out.to_string(index=False));out.to_csv(tab/'sea_primary.tsv',sep='\t',index=False)
