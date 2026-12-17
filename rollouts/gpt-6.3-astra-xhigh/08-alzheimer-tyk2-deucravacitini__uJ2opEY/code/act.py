import zipfile
from common import *

d,m,f=[pd.read_csv(A/f'ACT_{n}.csv') for n in ['donors','metrics','file_urls']]
d['age']=pd.to_numeric(d.age.replace({'90-94':'92','95-99':'97','100+':'100'}))
with zipfile.ZipFile(D/'ACT_rnaseq.zip') as z:
 g=pd.read_csv(z.open('rows-genes.csv')).set_index('gene_id').gene_symbol
 mat=pd.read_csv(z.open('fpkm_table_unnormalized.csv'),index_col=0)
sets=sorted(set(sum(list(PANELS.values()),[])+SINGLE))
mat=mat[mat.index.map(g).isin(sets)].copy()
mat.index=mat.index.map(g); mat=mat.groupby(level=0).sum().T
mat.index=mat.index.astype(int); mat.index.name='rnaseq_profile_id'
meta=f.merge(d,on='donor_id',validate='many_to_one').merge(m,on=['donor_id','structure_acronym'],validate='one_to_one')
mat=meta.set_index('rnaseq_profile_id').join(mat,validate='one_to_one')
rows=[]
for region in ['HIP','TCx','PCx','FWM']:
 x=mat.loc[mat.structure_acronym==region].dropna(subset=['ihc_ptdp_43_ffpe','rna_integrity_number']).copy()
 assert x.donor_id.is_unique
 x['TDP']=np.log2(x.ihc_ptdp_43_ffpe)
 x['TDP']=(x.TDP-x.TDP.mean())/x.TDP.std()
 x['ADclinical']=x.dsm_iv_clinical_diagnosis.eq("Alzheimer's Disease Type")
 x['ADpath']=x.nia_reagan>=2
 x['pTau']=np.log2(1+x.ihc_at8_ffpe); x['amyloid']=np.log2(1+x.ihc_a_beta_ffpe)
 x['IFNG_protein']=np.log2(.01+x.ifn_g_pg_per_mg)
 log=np.log2(.1+x[mat.columns.intersection(sets)])
 x[log.columns]=log
 for key,panel in PANELS.items(): x[key],_=score(log,panel)
 print(region,'eligible',len(x),'AD clinical',sum(x.ADclinical),'AD pathology',sum(x.ADpath),'both',sum(x.ADclinical & x.ADpath),'none positive/negative threshold:',x.ihc_ptdp_43_ffpe.agg(['min','max']).to_dict(),'IFNG protein',x.IFNG_protein.notna().sum())
 x.to_csv(A/f'act_{region}_donor_outcomes.csv')
 cov='age + C(sex) + rna_integrity_number + ever_tbi_w_loc + pTau + amyloid'
 designs={'clinical_AD':(x[x.ADclinical],cov),'path_AD':(x[x.ADpath],cov),'all':(x,cov+' + ADclinical'),
          'path_AD_cell_sensitivity':(x[x.ADpath],cov+' + Microglia_markers + Astrocyte_markers'),
          'path_AD_unadjusted':(x[x.ADpath],'1')}
 for end in ['IFN_I','IFN_II','NFkB','Housekeeping','IFNG_protein','TYK2','JAK1','STAT1','IFNAR1','IFNAR2']:
  for model,(df,c) in designs.items():
   out=fit(df,end,'TDP + '+c,'TDP',dict(region=region,model=model))
   if out:rows.append(out)
a=pd.DataFrame(rows); a['q_pathAD']=np.nan
idx=a.model.eq('path_AD');a.loc[idx,'q_pathAD']=multipletests(a.loc[idx,'p'],method='fdr_bh')[1]
a.to_csv(A/'act_results.csv',index=False)
print(a[a.region.isin(['HIP','TCx'])&a.model.isin(['path_AD','clinical_AD','path_AD_cell_sensitivity'])].round(4).to_string(index=False))
