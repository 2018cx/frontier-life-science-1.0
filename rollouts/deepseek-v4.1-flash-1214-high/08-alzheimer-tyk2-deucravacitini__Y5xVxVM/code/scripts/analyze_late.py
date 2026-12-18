import os,re,gzip,glob
import numpy as np, pandas as pd
import h5py
from scipy import sparse,stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
base='/app/analysis/disease/late'
# Parse sample-level fields from GEO series matrix.
lines=gzip.open('/app/analysis/disease/GSE352490_series_matrix.txt.gz','rt').read().splitlines()
def vals(prefix):
    z=[x for x in lines if x.startswith(prefix)]
    return [[y.strip('"') for y in x.split('\t')[1:]] for x in z]
gsms=vals('!Sample_geo_accession')[0]; titles=vals('!Sample_title')[0]
chars=vals('!Sample_characteristics_ch1')
meta=[]
for i,gsm in enumerate(gsms):
    rec={'gsm':gsm,'title':titles[i]}
    for row in chars:
        v=row[i] if i<len(row) else ''
        if ':' in v:
            k,val=v.split(':',1); rec[k.strip().lower()]=val.strip()
    meta.append(rec)
meta=pd.DataFrame(meta)
# stage is unambiguous from title; retain only source-recorded age/sex.
meta['stage']=meta.title.str.extract(r'LATE stage (\d)').astype(int)
meta['sex']=meta['sex'].str.lower()
meta['age']=pd.to_numeric(meta['age'],errors='coerce'); meta['age_missing']=meta['age'].isna().astype(int); meta['age']=meta['age'].fillna(meta['age'].median())
print('SAMPLE METADATA')
print(meta[['gsm','stage','age','sex','title']].to_string(index=False))
# Read each matrix and pseudobulk passing QC cells.
rows=[]; ctype_rows=[]
features=None
for p in sorted(glob.glob(base+'/*cell_feature_matrix.h5')):
    gsm=os.path.basename(p).split('_')[0]
    with h5py.File(p) as f:
        mat=sparse.csc_matrix((f['matrix/data'][:],f['matrix/indices'][:],f['matrix/indptr'][:]),shape=(len(f['matrix/features/name']),len(f['matrix/indptr'])-1))
        features=np.array([x.decode() for x in f['matrix/features/name'][:]]); ftypes=np.array([x.decode() for x in f['matrix/features/feature_type'][:]])
    mp=glob.glob(base+f'/{gsm}_*cell_metadata.csv.gz')[0]
    md=pd.read_csv(mp)
    if len(md)!=mat.shape[1]: raise RuntimeError((gsm,len(md),mat.shape))
    keep=md.qc_pass.astype(str).str.lower().eq('true').to_numpy()
    total=np.asarray(mat[:,keep].sum(axis=1)).ravel()
    rec={'gsm':gsm}; rec.update({g:float(total[j]) for j,g in enumerate(features)}); rows.append(rec)
    for ct in ['ExcN','InhN','Micro/Macro/T']:
        k=keep & md.celltype.eq(ct).fillna(False).to_numpy()
        if k.sum()>=20:
            z=np.asarray(mat[:,k].sum(axis=1)).ravel(); r={'gsm':gsm,'celltype':ct,'ncells':int(k.sum()),'total':float(z.sum())}
            r.update({g:float(z[j]) for j,g in enumerate(features)}); ctype_rows.append(r)
pb=pd.DataFrame(rows).merge(meta[['gsm','stage','age','sex','age_missing']],on='gsm')
ct=pd.DataFrame(ctype_rows).merge(meta[['gsm','stage','age','sex','age_missing']],on='gsm')
def cpm(x,total): return np.log2((x+0.5)/(total+0.5)*1e6)
panel_cols=list(features)
gene_cols=[g for g,f in zip(features,ftypes) if f=='Gene Expression']
pb['total_panel']=pb[gene_cols].sum(axis=1)
ct['total']=ct[gene_cols].sum(axis=1)
for g in ['OAS3','IFITM3','B2M','STAT3','TBK1','TREM2','TYROBP','GFAP','TARDBP','CE_STMN2','CE_UNC13A']:
    if g in pb: pb[g+'_l2cpm']=cpm(pb[g],pb.total_panel)
# Linear models: log2 CPM ~ high TDP stage + age + sex + composition (all-cell model).
high=(pb.stage>=2).astype(int)
sexmale=(pb.sex=='male').astype(int)
# cell type proportions from per-type matrices, denominator all QC cells per donor (not exactly due only selected types; include three relevant fractions)
# use fractions of ExcN, InhN, Micro among total QC cells computed from metadata
qtotal={}
for gsm in pb.gsm:
    mp=glob.glob(base+f'/{gsm}_*cell_metadata.csv.gz')[0]
    md=pd.read_csv(mp,usecols=['qc_pass','celltype']); qtotal[gsm]=md.qc_pass.astype(str).str.lower().eq('true').sum()
ct['frac']=ct.ncells/ct.gsm.map(qtotal)
comp=ct.pivot_table(index='gsm',columns='celltype',values='frac',fill_value=0).reindex(pb.gsm).fillna(0)
X0=pd.DataFrame({'high':high.to_numpy(),'age':pb.age.to_numpy(),'male':sexmale.to_numpy(),'age_missing':pb.age_missing.to_numpy()},index=pb.index)
X1=pd.concat([X0,comp.reset_index(drop=True)],axis=1); X1=sm.add_constant(X1.astype(float))
X0=sm.add_constant(X0.astype(float))
out=[]
for g in ['OAS3','IFITM3','B2M','STAT3','TBK1','TREM2','TYROBP','GFAP','TARDBP','CE_STMN2','CE_UNC13A']:
    col=g+'_l2cpm'
    if col not in pb: continue
    y=pb[col].to_numpy()
    for name,X in [('unadjusted',sm.add_constant(high.to_numpy().astype(float))),('adjusted',X1)]:
        m=sm.OLS(y,X).fit()
        out.append({'gene':g,'model':name,'coef_high':m.params[1 if name=='unadjusted' else 'high'],'se':m.bse[1 if name=='unadjusted' else 'high'],'p':m.pvalues[1 if name=='unadjusted' else 'high']})
    # donor-level rank test avoids log-normal assumptions
    u=stats.mannwhitneyu(y[high.eq(1)],y[high.eq(0)],alternative='two-sided')
    out.append({'gene':g,'model':'MannWhitney','coef_high':np.median(y[high.eq(1)])-np.median(y[high.eq(0)]),'se':np.nan,'p':u.pvalue})
res=pd.DataFrame(out)
for model in res.model.unique():
    m=res.model.eq(model); res.loc[m,'q_BH_within_model']=multipletests(res.loc[m,'p'],method='fdr_bh')[1]
# Composite of the three measured transcripts with canonical type-I/IFN-responsive annotations.
for g in ['OAS3','IFITM3','B2M']:
    v=pb[g+'_l2cpm']; pb[g+'_z']=(v-v.mean())/v.std(ddof=1)
pb['measured_ifn3_z']=pb[['OAS3_z','IFITM3_z','B2M_z']].mean(axis=1)
mi=sm.OLS(pb.measured_ifn3_z.to_numpy(),X1).fit()
print('\nMEASURED TYPE-I/IFN 3-GENE COMPOSITE, ADJUSTED')
print('coef_high',mi.params['high'],'se',mi.bse['high'],'p',mi.pvalues['high'],'q_not_applicable_single_composite')
res.to_csv('/app/analysis/outputs/late_donor_gene_stats.csv',index=False)
print('\nDONOR PSEUDOBULK STATS (positive coefficient = LATE 2/3 higher)')
print(res.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
print('\nDONOR LEVEL VALUES')
show=['gsm','stage','age','sex']+[g+'_l2cpm' for g in ['OAS3','IFITM3','B2M','STAT3','CE_STMN2','CE_UNC13A']]
print(pb[show].to_string(index=False,float_format=lambda x:f'{x:.3f}'))
# Cell-type-specific high-vs-low estimates, age/sex adjusted.
ctype=[]
for (name,gp) in ct.groupby('celltype'):
    for g in ['OAS3','IFITM3','B2M','STAT3','CE_STMN2','CE_UNC13A']:
        y=cpm(gp[g],gp.total); X=sm.add_constant(pd.DataFrame({'high':(gp.stage>=2).astype(float).to_numpy(),'age':gp.age.to_numpy(),'male':(gp.sex=='male').astype(float).to_numpy()},index=gp.index))
        m=sm.OLS(y,X).fit(); ctype.append({'celltype':name,'gene':g,'coef_high':m.params['high'],'se':m.bse['high'],'p':m.pvalues['high'],'n0':int((gp.stage==0).sum()),'n23':int((gp.stage>=2).sum())})
ctype=pd.DataFrame(ctype); ctype.to_csv('/app/analysis/outputs/late_celltype_stats.csv',index=False)
print('\nCELL TYPE STRATIFIED')
print(ctype.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
