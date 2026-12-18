import pandas as pd, numpy as np
from scipy import stats
p='/app/analysis/pubchem_ibuprofen_assaysummary.csv'
df=pd.read_csv(p,comment='#')
# Scope to direct biochemical/whole-cell assays of PTGS1 and PTGS2 (explicit genes), with numeric potency
mapacc={'P23219':'PTGS1','P05979':'PTGS1_ovine','Q63921':'PTGS1_rat','O62664':'PTGS1_bovine','P35354':'PTGS2','P79208':'PTGS2_sheep','Q05769':'PTGS2_mouse'}
x=df[df['Target Accession'].isin(mapacc)].copy()
x['isoform']=x['Target Accession'].map(mapacc)
x['activity_desc']=x['Activity Name'].astype(str)+' '+x['Assay Name'].astype(str)
# Exclude selectivity-index rows which lack numeric value and explicitly high-level ratios
num=x[pd.to_numeric(x['Activity Value [uM]'],errors='coerce').notna()].copy()
num['uM']=pd.to_numeric(num['Activity Value [uM]'])
# Explicit IC50 only, exclude "ratio" assay name
ic=num[num['Activity Name'].eq('IC50') & ~num['Assay Name'].str.contains('ratio',case=False,na=False)]
print('All rows targeting PTGS accessions:',len(x))
print('Numeric IC50 rows:',len(ic))
print(ic.groupby('isoform')['uM'].agg(['count','median','min','max']).to_string())
print('\nUnique assays by isoform:')
print(ic.groupby('isoform')['AID'].nunique().to_string())
# scalar summary: per assay/isoform median
u=ic.groupby(['isoform','AID'],as_index=False).agg(uM=('uM','median'))
print('\nAssay-level medians counts and summary:')
print(u.groupby('isoform')['uM'].agg(['count','median','min','max']).to_string())
# Compare PTGS1 vs PTGS2 assay-level same AID pairs where both present
piv=u.pivot(index='AID',columns='isoform',values='uM')
pairs=[]
for aid,row in piv.iterrows():
 a=row.get('PTGS1'); b=row.get('PTGS2')
 if pd.notna(a) and pd.notna(b): pairs.append((aid,a,b,a/b))
print('\nSame-assay paired PTGS1/PTGS2 values, n=',len(pairs))
for row in pairs: print('%9d %10.4f %10.4f ratio=%8.3f'%row)
if pairs:
 ar=np.array([[r[1],r[2]] for r in pairs])
 logdiff=np.log2(ar[:,0]/ar[:,1])
 print('paired log2(PTGS1/PTGS2) mean %.3f median %.3f IQR %.3f..%.3f'%(logdiff.mean(),np.median(logdiff),*np.percentile(logdiff,[25,75])))
 print('two-sided log-ratio sign/Wilcoxon p',stats.wilcoxon(logdiff).pvalue if np.any(logdiff) else np.nan)
 # paired t after log
 print('paired t log-ratio p',stats.ttest_1samp(logdiff,0).pvalue)
# all assay-level assay independent? reports N=24 PTGS1, N=23 PTGS2 etc
