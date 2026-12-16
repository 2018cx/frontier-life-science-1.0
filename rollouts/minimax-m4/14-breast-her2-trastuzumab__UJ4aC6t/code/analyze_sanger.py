import pandas as pd,numpy as np,csv,os
base='/app/analysis/geo'
# ERBB2 GRCh38 locus
CHR='17'; START=39688000; END=39728000
cn=pd.read_csv(base+'/sanger_copy_number.csv',low_memory=False)
cn['Chromosome']=cn['Chromosome'].astype(str).str.replace('chr','',regex=False)
x=cn[(cn.Chromosome==CHR)&(cn.End>=START)&(cn.Start<=END)].copy()
x['overlap']=np.minimum(x.End,END)-np.maximum(x.Start,START)
x=x[x.overlap>0]
x['weighted']=x.overlap*x.Segment_Mean
agg=x.groupby('DepMap_ID').agg(weighted=('weighted','sum'),overlap=('overlap','sum'),nseg=('Segment_Mean','size'),max_seg=('Segment_Mean','max')).reset_index()
agg['erbb2_cn_ratio']=agg.weighted/agg.overlap
# gene effect
with open(base+'/sanger_gene_effect.csv') as f: h=next(csv.reader(f))
j=h.index('ERBB2 (2064)')
ge=pd.read_csv(base+'/sanger_gene_effect.csv',usecols=[0,j],low_memory=False).rename(columns={'Unnamed: 0':'DepMap_ID','ERBB2 (2064)':'sanger_gene_effect'})
with open(base+'/sanger_gene_dependency.csv') as f: h2=next(csv.reader(f))
j2=h2.index('ERBB2 (2064)')
gd=pd.read_csv(base+'/sanger_gene_dependency.csv',usecols=[0,j2],low_memory=False).rename(columns={'line':'DepMap_ID','Unnamed: 0':'DepMap_ID','ERBB2 (2064)':'sanger_dependency'})
m=pd.read_csv(base+'/model_23q2.csv',low_memory=False)
d=m.merge(agg,left_on='ModelID',right_on='DepMap_ID',how='inner').merge(ge,left_on='ModelID',right_on='DepMap_ID',how='left',suffixes=('','_x')).merge(gd,left_on='ModelID',right_on='DepMap_ID',how='left',suffixes=('','_y'))
# remove duplicate IDs
d=d.loc[:,~d.columns.duplicated()]
d['is_breast']=d.OncotreeLineage.eq('Breast')
b=d[d.is_breast].copy()
print('Sanger overlap',len(d),'breast',len(b),'breast with CN',b.erbb2_cn_ratio.notna().sum(),'effect',b.sanger_gene_effect.notna().sum())
print(b[['ModelID','CellLineName','LegacyMolecularSubtype','erbb2_cn_ratio','sanger_gene_effect','sanger_dependency']].sort_values('erbb2_cn_ratio',ascending=False).to_string(index=False))
print('all breast CN quantiles',b.erbb2_cn_ratio.quantile([0,.1,.25,.5,.75,.9,.95,.99,1]).to_dict())
print('effect quantiles',b.sanger_gene_effect.quantile([0,.1,.25,.5,.75,.9,.95,.99,1]).to_dict())
d.to_csv('/app/analysis/sanger_erbb2.tsv',sep='\t',index=False)
