import h5py
from common import *

def decode(x):
 if isinstance(x,h5py.Group):
  return pd.Categorical.from_codes(x['codes'][:],np.array(decode(x['categories']))).astype(object)
 d=x[:]
 return np.array([i.decode() if isinstance(i,bytes) else i for i in d])

BULK_FIELDS={'Donor ID':'donor','Brain Region':'region','Supertype':'subtype','Number of nuclei':'nuclei',
 'Overall AD neuropathological Change':'ADNC','LATE':'late','Age at Death':'age','Sex':'sex','PMI':'pmi',
 'RIN':'rin','Highest Lewy Body Disease':'lewy','Braak':'braak','Thal':'thal','APOE Genotype':'apoe',
 'cell_prep_type':'prep','Subclass':'subclass'}

allgenes=sorted(set(sum(list(PANELS.values()),[])+SINGLE))
rows=[]
for cell in ['Immune','Astrocyte']:
 with h5py.File(D/f'SEAAD_{cell}.h5ad') as h:
  meta=pd.DataFrame({v:decode(h['obs'][k]) for k,v in BULK_FIELDS.items()})
  var=pd.Index(decode(h['var/index'])); print(cell,'shape',h['X'].shape,'prep levels',meta.prep.value_counts().to_dict(),'subtypes',meta.subtype.value_counts().to_dict(),flush=True)
  gene_idx=sorted([var.get_loc(g) for g in allgenes if g in var]); usegenes=list(var[gene_idx]); count=np.empty((len(meta),len(gene_idx))); tot=np.empty(len(meta)); nonint=0
  for start in range(0,len(meta),96):
   ct=h['X'][start:start+96,:];tot[start:start+len(ct)]=ct.sum(axis=1);count[start:start+len(ct)]=ct[:,gene_idx]
   nonint+=np.count_nonzero(ct!=np.rint(ct))
  print(cell,'noninteger entries',nonint,'total UMI median',np.median(tot),'nuclei median',meta.nuclei.median(),flush=True)
  assert nonint==0
 meta['umi']=tot
 meta=meta.join(pd.DataFrame(count,columns=usegenes))
 if cell=='Immune':
  meta=meta[meta.subtype.str.contains('Micro|PVM',case=False,na=False)]
 # Sum raw counts across subtypes and libraries, keeping one row per donor and region.
 gb=meta.groupby(['donor','region'],observed=True)
 dd=gb[['nuclei','umi']+usegenes].sum().join(gb[['ADNC','late','age','sex','pmi','lewy','braak','thal','apoe']].first()).join(gb['rin'].mean())
 dd=dd.reset_index().query('nuclei >= 50 and umi > 0').copy()
 dd['TDP']=dd.late.str.startswith('LATE Stage').astype(int)
 for c in ['age','pmi','rin']: dd[c]=pd.to_numeric(dd[c],errors='coerce')
 dd['AD'] = dd.ADNC.isin(['Intermediate','High']).astype(int)
 dd['LB']=~dd.lewy.fillna('Not Identified').str.startswith('Not Identified')
 dmeta=pd.read_csv(A/'SEA-AD_disease.csv').set_index('donor_label')
 assert (dd.late.to_numpy()==dmeta.loc[dd.donor,'LATE'].to_numpy()).all()
 dd['cps']=dmeta.loc[dd.donor,'CPS_Global'].to_numpy()
 dd['CPS']=pd.to_numeric(dd.cps,errors='coerce')
 dd['APOE4']=dd.apoe.fillna('').str.contains('4'); dd['logN']=np.log(dd.nuclei)
 if 'IFNB1' in dd:
  print(cell,'IFNB1 donor-region nonzero',((dd.IFNB1>0).groupby(dd.region).sum()).to_dict(),flush=True)
 for r in ['MTG','HIP','MEC','LEC','DFC','V1C']:
  d=dd[(dd.region==r)&(dd.late!='Unclassifiable')].copy()
  log=np.log2(0.5+d[usegenes].div(d.umi,axis=0)*1e6)
  d[usegenes]=log
  panel_members={}
  for key,panel in PANELS.items(): d[key],panel_members[key]=score(log,panel)
  print(cell,r,'qualified',len(d),'strata',pd.crosstab(d.ADNC,d.late).to_dict(),'panel sizes',{k:len(v) for k,v in panel_members.items()},flush=True)
  d.to_csv(A/f'sea_{cell}_{r}_donor_logcpm.csv',index=False)
  cases=d[d.AD==1]
  models={
   'AD_base':(cases,'TDP + C(ADNC) + age + C(sex) + pmi + rin','TDP'),
   'AD_CPS_LB_APOE':(cases,'TDP + C(ADNC) + age + C(sex) + pmi + rin + CPS + LB + APOE4','TDP'),
   'AD_stage23':(cases[cases.late!='LATE Stage 1'],'TDP + C(ADNC) + age + C(sex) + pmi + rin','TDP'),
   'AD_high_only':(cases[cases.ADNC=='High'],'TDP + age + C(sex) + pmi + rin','TDP'),
   'AD_unadjusted':(cases,'TDP','TDP'),
   'AD_nuclei_sensitivity':(cases,'TDP + C(ADNC) + age + C(sex) + pmi + rin + logN','TDP'),
   'AD_less_vs_ADNC_interaction':(d,'TDP * AD + age + C(sex) + pmi + rin','TDP:AD'),
   'AD_TDPneg_vs_ADless_TDPneg':(d[d.TDP==0],'AD + age + C(sex) + pmi + rin','AD'),
  }
  for target in ['IFN_I','IFN_II','NFkB','Housekeeping']+SINGLE+PANELS['IFN_I']:
   for model,(df,predictors,term) in models.items():
    if target not in df or df[target].nunique()<3 or len(df)<12:continue
    row=fit(df,target,predictors,term,dict(cell=cell,region=r,model=model,n_tdp_positive=int(df.TDP.sum())))
    if row: rows.append(row)
out=pd.DataFrame(rows); out['q_primary']=np.nan
primary=out.model.eq('AD_base') & out.endpoint.isin(['IFN_I','IFN_II','NFkB','Housekeeping','TYK2'])
out.loc[primary,'q_primary']=multipletests(out.loc[primary,'p'],method='fdr_bh')[1]
out.to_csv(A/'sea_results.csv',index=False)
print(out[(out.region.isin(['MTG','HIP','MEC','LEC'])) & out.endpoint.isin(['IFN_I','IFN_II','NFkB','Housekeeping','TYK2']) & out.model.isin(['AD_base','AD_CPS_LB_APOE','AD_stage23','AD_high_only'])].round(4).to_string(index=False))
