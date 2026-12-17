"""Direct regional pathology contrast and within-person anatomic specificity."""
from common import *
import patsy
allpath=pd.concat([pd.read_csv(A/f'neuropath_{r}.csv') for r in ['Hip-MEC','MTG','DFC']])
path=allpath[allpath['analysis region']=='Grey matter'].rename(columns={'Donor ID':'donor','brain region':'region','number of pTDP43 positive cells':'nptdp','percent pTDP43 positive area':'pct','percent AT8 positive area':'tau','percent 6e10 positive area':'amy','percent Iba1 positive area':'iba','percent GFAP positive area':'gfap','AT8 and pTDP43 area analyzed':'area'})
path=path[['donor','region','nptdp','pct','tau','amy','iba','gfap','area']].dropna(subset=['nptdp','area']); assert (path.area>0).all()
path['local']=(path.nptdp>0).astype(int);path['burden']=np.log2(1+path.nptdp*1e6/path.area)
path['t']=np.log1p(path.tau);path['a']=np.log1p(path.amy);path['lnarea']=np.log(path.area)
print('All grey matter measures by donor LATE stage, locally positive/total:')
dx=pd.read_csv(A/'SEA-AD_disease.csv').rename(columns={'donor_label':'donor'});print(path.merge(dx,on='donor').groupby(['region','LATE']).local.agg(['sum','size']).to_string())
rows=[];rng=np.random.default_rng(746)
for cell in ['Immune','Astrocyte','Sub-CA1','CA2-4','DG']:
 df=pd.read_csv(A/f'pb_{cell}.csv').merge(path,on=['donor','region'],validate='one_to_one')
 df=df[df.AD==1].copy();df.to_csv(A/f'local_{cell}.csv',index=False)
 endpoints=['IFN_I','TYK2','IFN_II','NFkB','Housekeeping','IFNa_empirical','alpha_minus_gamma']
 for region,d in df.groupby('region'):
  d=d.dropna(subset=['rin','age','sex','pmi','ADNC','t','a']).reset_index(drop=True)
  if len(d)<15 or min(d.local.sum(),(1-d.local).sum())<4:continue
  print(cell,region,'AD local vs stage:',pd.crosstab(d.late,d.local).to_dict(),'local group medians',d.groupby('local')[['tau','amy','nptdp']].median().round(3).to_dict())
  base='C(ADNC) + age + C(sex) + pmi + rin'; tissue=base+' + t + a'; ext=tissue+' + lnarea + logN'+(' + multi' if d.multi.nunique()>1 else '')
  models=[('local','binary',base),('local','histology',tissue),('local','sampling',ext),('burden','density',tissue)]
  for end in endpoints:
   for term,model,cov in models:
    x=fit(d,end,term+' + '+cov,term,dict(cell=cell,region=region,model=model,positive=int(d.local.sum())))
    if not x:continue
    if end in ['IFN_I','TYK2'] and model=='histology':
     # Leave one donor out, and simulate conditional null by permuting reduced-model residuals within ADNC.
     X=patsy.dmatrix(cov,d,return_type='dataframe').values;v=d.local.to_numpy();y=d[end].to_numpy();rr=np.eye(len(d))-X@np.linalg.pinv(X);rv=rr@v;ry=rr@y
     order=np.tile(np.arange(len(y)),(9999,1))
     for ix in d.groupby('ADNC').groups.values():
      ii=np.array(ix);order[:,ii]=ii[rng.random((len(order),len(ii))).argsort(axis=1)]
     obs=abs(ry@rv);x['perm_p']=(1+(abs(ry[order]@rv)>=obs-1e-10).sum())/10000
     Z=np.column_stack([X,v]);betas=[np.linalg.lstsq(np.delete(Z,k,0),np.delete(y,k),rcond=None)[0][-1] for k in range(len(d))];x['loo_min']=min(betas);x['loo_max']=max(betas)
    rows.append(x)
 if cell not in ['Immune','Astrocyte']:continue
 use=df.dropna(subset=['rin','t','a','local','multi']).copy();use=use.groupby('donor').filter(lambda q:len(q)>1)
 print(cell,'within-donor regional observations',len(use),'donors',use.donor.nunique(),'discordant donors',(use.groupby('donor').local.nunique()==2).sum())
 for end in endpoints:
  for term in ['local','burden']:
   # RIN is invariant within donor, hence absorbed by the donor intercepts.
   design=f'{end} ~ {term} + C(donor) + C(region) + t + a + multi + logN'
   ols=smf.ols(design,use)
   assert np.linalg.matrix_rank(ols.exog)==ols.exog.shape[1]
   f=ols.fit(cov_type='cluster',cov_kwds={'groups':use.donor},use_t=True);lo,hi=f.conf_int().loc[term]
   rows.append(dict(cell=cell,region='paired',model='fixed_'+term,n=use.donor.nunique(),endpoint=end,beta=f.params[term],lo=lo,hi=hi,p=f.pvalues[term]))
res=pd.DataFrame(rows);res['q_local']=np.nan
idx=res.model.eq('histology');res.loc[idx,'q_local']=multipletests(res.loc[idx,'p'],method='fdr_bh')[1]
res.to_csv(A/'local_results.csv',index=False)
print('regional tests',idx.sum(),'minimum q',res.q_local.min()); print(res[res.model.isin(['histology','fixed_local']) & res.endpoint.isin(['IFN_I','TYK2','IFNa_empirical','alpha_minus_gamma','NFkB'])].round(4).to_string(index=False))
