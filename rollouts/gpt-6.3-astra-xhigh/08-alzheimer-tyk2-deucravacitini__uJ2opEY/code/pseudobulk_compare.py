from pathlib import Path
import numpy as np,pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy import stats
A=Path(__file__).resolve().parent; D=A.parent/'data'
dis=pd.read_csv(A/'SEA-AD_disease.csv').set_index('donor_label')
# Targeted signalling/pathway diagnostics; no formal preregistration.
G={'IFN_I':['IFI6','IFI27','IFI44','IFI44L','IFIT1','IFIT2','IFIT3','ISG15','MX1','MX2','OAS1','OAS2','OAS3','OASL','RSAD2','USP18'],
'IFN_II':['CIITA','CXCL9','GBP1','GBP2','GBP5','IDO1','IRF1','TAP1','PSMB9'],
'NFkB':['CCL2','CCL3','ICAM1','IL1B','NFKBIA','PTGS2','RELB','TNFAIP3'],
'Housekeeping':['ACTB','EEF1A1','GAPDH','HPRT1','PPIA','RPLP0','TBP'],
'TYK2':['TYK2'],'Regulators':['IFNAR1','IFNAR2','JAK1','JAK2','JAK3','STAT1','STAT2','IRF9','IFNB1']}
empirical=pd.read_csv(A/'empirical_signatures.csv')
G['IFNa_empirical']=empirical['IFNa_derived'].dropna().tolist()
G['IFNg_empirical']=empirical['IFNg_derived'].dropna().tolist()
def dec(x):
 if isinstance(x,h5py.Group):return pd.Categorical.from_codes(x['codes'][:],np.array(dec(x['categories']))).astype(object)
 x=x[:];return np.array([i.decode() if isinstance(i,bytes) else i for i in x])
import h5py
rows=[]
for cell in ['Immune','Astrocyte','Sub-CA1','CA2-4','DG']:
 with h5py.File(D/f'SEAAD_{cell}.h5ad') as h:
  ix=pd.Index(dec(h['var/index']));
  fields={'Donor ID':'donor','Brain Region':'region','Supertype':'subtype','Number of nuclei':'nuclei','Overall AD neuropathological Change':'ADNC','LATE':'late','Age at Death':'age','Sex':'sex','PMI':'pmi','RIN':'rin','Highest Lewy Body Disease':'lewy','APOE Genotype':'apoe','Subclass':'subclass'}
  m=pd.DataFrame({v:dec(h['obs'][k]) for k,v in fields.items()})
  if cell=='Immune':keep=m.subtype.str.contains('Micro|PVM',case=False,na=False).to_numpy()
  else:keep=np.ones(len(m),dtype=bool)
  print(cell,'library-supertype rows before filtering',len(m),'subtypes',m.subtype.nunique())
  wanted=sorted(set(sum(G.values(),[])) & set(ix))
  idx=sorted(ix.get_loc(x) for x in wanted)
  genes=[ix[i] for i in idx]
  counts=np.zeros((len(m),len(genes)))
  for st in range(0,len(m),64):
   en=min(st+64,len(m)); counts[st:en]=h['X'][st:en,idx]
  m['umi']=h['X'][:].sum(axis=1)
  m['method']=dec(h['obs/method'])
  m['multi_nuc']=m.nuclei*m.method.eq('10xMulti')
  m['pvm1']=m.nuclei*m.subtype.eq('Micro-PVM_1')
  m['pvm3']=m.nuclei*m.subtype.eq('Micro-PVM_3-SEAAD')
  m=m.loc[keep].copy()
  for k,g in enumerate(genes):m[g]=counts[keep,k]
  gb=m.groupby(['donor','region'],observed=True)
  z=gb[['nuclei','umi','multi_nuc','pvm1','pvm3']+genes].sum().join(gb[['ADNC','late','age','sex','pmi','lewy','apoe']].first()).join(gb.rin.mean()).reset_index()
  z=z.query("region in ['HIP','MTG','MEC','LEC'] and nuclei>=50 and umi>0 and late != 'Unclassifiable'").copy()
  z['TDP']=z.late.str.startswith('LATE Stage').astype(int);z['AD']=z.ADNC.isin(['Intermediate','High']).astype(int)
  z['age']=pd.to_numeric(z.age,errors='coerce');z['pmi']=pd.to_numeric(z.pmi,errors='coerce');z['rin']=pd.to_numeric(z.rin,errors='coerce')
  z['lb']=~z.lewy.fillna('Not Identified').str.startswith('Not Identified');z['apoe4']=z.apoe.fillna('').str.contains('4'); z['logN']=np.log(z.nuclei)
  assert np.all(z.late.to_numpy()==dis.loc[z.donor,'LATE'].to_numpy())
  for c,genes0 in G.items():
   use=[g for g in genes0 if g in genes]; v=z[use].div(z.umi,axis=0)*1e6
   log=np.log2(v+0.5); z[c]=log.mean(axis=1)
   if 'empirical' in c: print(cell,c,len(use),'mapped')
  z['alpha_minus_gamma']=z.IFNa_empirical-z.IFNg_empirical
  z['multi']=z.multi_nuc/z.nuclei; z['s1']=z.pvm1/z.nuclei; z['s3']=z.pvm3/z.nuclei
  print(cell,'counts',len(z),pd.crosstab(z.region,z.TDP).to_dict(),flush=True)
  z.to_csv(A/f'pb_{cell}.csv',index=False)
  for reg in ['HIP','MTG','MEC','LEC']:
   q=z[(z.region==reg)&(z.AD==1)].copy();
   for c in list(G)+['alpha_minus_gamma']:
    extra=(' + multi' if q.multi.nunique()>1 else '')+(' + s1 + s3' if cell=='Immune' else '')
    for model,form in [('basic',f'{c} ~ TDP + C(ADNC) + age + C(sex) + pmi + rin'),('adjusted',f'{c} ~ TDP + C(ADNC) + age + C(sex) + pmi + rin + lb + apoe4 + logN'+extra)]:
     if len(q)<15:continue
     f=smf.ols(form,q).fit(cov_type='HC3',use_t=True)
     if np.linalg.matrix_rank(f.model.exog)<f.model.exog.shape[1] or f.df_resid<4:continue
     lo,hi=f.conf_int().loc['TDP'];rows.append(dict(cell=cell,region=reg,endpoint=c,model=model,n=int(f.nobs),beta=f.params.TDP,lo=lo,hi=hi,p=f.pvalues.TDP,ntdp=int(q.TDP.sum())))
out=pd.DataFrame(rows);out['q']=np.nan
for cell,ix in out[(out.model=='basic') & out.endpoint.isin(['IFN_I','IFN_II','NFkB','Housekeeping','TYK2'])].groupby('cell').groups.items():
 out.loc[ix,'q']=multipletests(out.loc[ix,'p'],method='fdr_bh')[1]
out.to_csv(A/'pb_results.csv',index=False)
sel=out.query("endpoint in ['IFN_I','IFN_II','NFkB','Housekeeping','TYK2'] and region in ['HIP','MTG'] and model=='basic'")
print(sel.round(3).to_string(index=False))
