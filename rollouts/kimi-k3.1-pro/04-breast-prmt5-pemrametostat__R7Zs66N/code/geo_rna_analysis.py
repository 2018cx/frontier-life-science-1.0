import pandas as pd,numpy as np,pathlib,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
root=pathlib.Path('/app/analysis/geo')
counts=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 x=str(f.name).replace('.gz','')
 sample=x.split('_')[0];group=x[len(sample)+1:].replace('_gene_counts.txt','')
 cell='MCF7' if 'MCF-7' in group else 'T47D'
 # must preserve replicate suffix outside condition
 if '_siPRMT5_' in group:cond='siPRMT5';rep=int(group.split('_siPRMT5_')[1])
 else:cond='siNG';rep=int(group.split('_siNG')[1])
 raw=pd.read_csv(f,sep='\t');print('FILE',f.name,'SHAPE',raw.shape,'COLS',raw.columns.tolist());print(raw.head().to_string(index=False))
 print(raw.tail().to_string(index=False))
 idcol=raw.columns[0];valcol=raw.columns[-1]
 s=raw.rename(columns={valcol:'count',idcol:'gene'})[['gene','count']];s['group']=group;s['sample']=sample;s['cell']=cell;s['condition']=cond;s['replicate']=rep
 counts.append(s)
a=pd.concat(counts)
assert a['sample'].nunique()==a.groupby('sample').ngroups.value_counts().shape[0]
long=a.reset_index(drop=True);long.to_csv(root/'raw_counts_long.csv.gz',index=False)
counts=long.pivot_table(index='gene',columns='sample',values='count',aggfunc='first')
met=long.drop_duplicates('sample').set_index('sample')[['group','cell','condition','replicate']].loc[counts.columns]
assert counts.notna().all().all();assert (counts>=0).all().all();assert np.allclose(counts,counts.astype(int))
print('META',met.to_string());print('LIBRARY_SIZE',counts.sum());print('ZERO_COUNTS',np.sum(counts==0,axis=1).describe());print('SUMCHECK',len(counts))
# Basic RNA differences with replicate-wise CI as an inference with n=3 no strong negative binomial assumptions
cpm=np.log2(counts/counts.sum()*1e6+1)
prmt=[i for i in counts.index if str(i).startswith('PRMT5') or str(i)=='10419'];print('PRMT5_IDENTIFIERS',prmt)
for key,g in met.groupby(['cell','condition']):
 ids=g.index;ref=ids[met.loc[ids,'condition'].iloc[0]=='siNG']
for cell in ['MCF7','T47D']:
 ctrl=met[(met.cell==cell)&(met.condition=='siNG')].index;pert=met[(met.cell==cell)&(met.condition=='siPRMT5')].index
 x=cpm[ctrl].mean(axis=1);y=cpm[pert].mean(axis=1)
 res=pd.DataFrame({'ctrl_mean_log2cpm':x,'PRMT5_mean_log2cpm':y,'log2FC':y-x})
 res['ctrl_var']=cpm[ctrl].var(axis=1,ddof=1);res['pert_var']=cpm[pert].var(axis=1,ddof=1)
 res['t_stat']=(y-x)/np.sqrt((res.ctrl_var+res.pert_var)/3)
 res['pvalue']=2*stats.t.sf(abs(res.t_stat),df=2*(3-1));res['fwdr_bh']=multipletests(res.pvalue.fillna(1),method='fdr_bh')[1]
 res.sort_values('pvalue').to_csv(root/(cell+'_ng_vs_prmt5_logcpm_stats.csv'))
 print('TARGET',cell,res.loc[res.index.intersection(['PRMT5','RB1','ESR1','FUS','CCNE1','CCNE2','CDK1','MKI67','MCM2','MCM3','MCM4','MCM5','MCM6','MCM7','PCNA','CDKN1A'])].to_string())
 print('DIFFGENES', (res.fwdr_bh<0.05).sum(),'top',res.sort_values('pvalue').head(10).to_string())
# normalized global distributions and control readouts
print('CPM_SUMMARY',cpm.apply(lambda x: np.median(x)).sort_values().to_string())
