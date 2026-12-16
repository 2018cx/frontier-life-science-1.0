import gzip,csv,re,io,os
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
os.makedirs('/app/analysis/GSE98460',exist_ok=True)
meta=[];table=[]
with gzip.open('/app/data/GSE98460_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
  meta.append(l)
 for l in f:
  if l.startswith('!series_matrix_table_end'):break
  table.append(l)
def row(prefix):
 return list(csv.reader([next(x for x in meta if x.startswith(prefix))],delimiter='\t'))[0][1:]
titles=row('!Sample_title')
chars={}
for l in meta:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=next(csv.reader([l],delimiter='\t'))[1:]
  key=vals[0].split(':',1)[0]
  chars[key]=[v.split(':',1)[1].strip() for v in vals]
expr=pd.read_csv(io.StringIO(''.join(table)),sep='\t',index_col=0);expr.index=expr.index.astype(str)
print('MATRIX',expr.shape,'range',expr.values.min(),expr.values.max())
samples=pd.DataFrame({'sample':expr.columns,'title':titles})
samples['patient']=[int(re.search(r'S1-(\d+)[ML]',x).group(1)) for x in titles]
samples['region']=['M' if re.search(r'S1-\d+M',x) else 'L' for x in titles]
for k,v in chars.items():samples[k]=v
print('SAMPLES',samples[['patient','region','bmi (kg/m2)']].to_string(index=False))
# Probe-to-Entrez mapping and NCBI's gene identity file; no activity annotations are used.
pe=pd.read_csv('/app/analysis/probe_entrez.csv',names=['probe_id','gene_id'])
gi=pd.read_csv('/app/data/Homo_sapiens.gene_info.gz',sep='\t',dtype=str)
sym=gi.set_index('Symbol')['GeneID'].to_dict()
targets=['CTSS','MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2','ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD']
# Use the highest-average probe if a gene has multiple mapped transcript clusters.
selected={}
for g in targets:
 ids=str(sym[g]).split('|') if g in sym else []
 probes=[]
 for _,r in pe[pe.gene_id.notna()].iterrows():
  if any(e in str(r.gene_id).split('//') for e in ids):probes.append(str(r.probe_id))
 probes=[p for p in probes if p in expr.index]
 if not selected.get(g) and probes:
  means=expr.loc[probes].mean(axis=1);selected[g]=means.idxmax()
print('SELECTED PROBES',selected)
miss=[g for g in targets if g not in selected];print('MISSING GENES',miss)
genes=pd.DataFrame({g:expr.loc[p] for g,p in selected.items()})
data=samples.set_index('sample').join(genes)
# z-score each gene before averaging; CTSS is excluded from both scores.
catabolic=[g for g in ['MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2'] if g in data]
homeostatic=[g for g in ['ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD'] if g in data]
assert 'CTSS' not in catabolic and 'CTSS' not in homeostatic
z=(genes-genes.mean())/genes.std(ddof=0)
data['catabolic']=z[catabolic].mean(axis=1)
data['homeostatic']=z[homeostatic].mean(axis=1)
data.to_csv('/app/analysis/GSE98460/sample_values.csv')
# Paired patient differences, medial minus lateral.
rows=[]
for g in ['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','ACAN','COL2A1','catabolic','homeostatic']:
 wide=data.pivot(index='patient',columns='region',values=g).dropna()
 d=wide.M-wide.L
 t=stats.ttest_rel(wide.M,wide.L)
 w=stats.wilcoxon(wide.M,wide.L)
 rows.append({'measure':g,'n_pairs':len(d),'medial_mean':wide.M.mean(),'lateral_mean':wide.L.mean(),'difference_MT_minus_LT':d.mean(),'sd_difference':d.std(),'fold_change_2pow_difference':2**d.mean() if g not in ['catabolic','homeostatic'] else np.nan,'paired_t_p':t.pvalue,'wilcoxon_p':w.pvalue,'n_medial_higher':int((d>0).sum()),'n_medial_lower':int((d<0).sum())})
res=pd.DataFrame(rows);res.to_csv('/app/analysis/GSE98460/paired_region_results.csv',index=False)
print('PAIRED RESULTS\n',res.to_string(index=False))
# Independent patient-level differences test co-movement of region effects.
diff=pd.DataFrame({g:data.pivot(index='patient',columns='region',values=g).M-data.pivot(index='patient',columns='region',values=g).L for g in ['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','catabolic','homeostatic']}).dropna()
corr=[]
for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','catabolic','homeostatic']:
 r,p=stats.pearsonr(diff.CTSS,diff[g]);rs,ps=stats.spearmanr(diff.CTSS,diff[g])
 corr.append({'measure':g,'pearson_r_with_CTSS_change':r,'pearson_p':p,'spearman_rho':rs,'spearman_p':ps,'n_pairs':len(diff)})
corr=pd.DataFrame(corr)
from statsmodels.stats.multitest import multipletests
corr['q_BH']=multipletests(corr.pearson_p,method='fdr_bh')[1]
corr.to_csv('/app/analysis/GSE98460/CTSS_change_correlations.csv',index=False)
print('CHANGE CORRELATIONS\n',pd.DataFrame(corr).to_string(index=False))
diff.to_csv('/app/analysis/GSE98460/patient_differences.csv')
fig,axs=plt.subplots(1,3,figsize=(11,3.6))
for ax,g in zip(axs,['CTSS','MMP13','catabolic']):
 wide=data.pivot(index='patient',columns='region',values=g)
 for _,r in wide.iterrows():ax.plot(['Lateral','Medial'],[r.L,r.M],color='0.65',alpha=.65,lw=.8)
 means=wide.mean();ax.plot(['Lateral','Medial'],[means.L,means.M],color='crimson',lw=2.5,marker='o')
 ax.set_title(g);ax.set_ylabel('normalized expression' if g!='catabolic' else 'catabolic z-score')
fig.tight_layout();fig.savefig('/app/analysis/GSE98460/paired_CTSS_MMP13_catabolic.png',dpi=180);plt.close(fig)
