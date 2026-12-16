"""Indirect perturbation analysis of mavacamten-treated mouse myocardium.

GSE326720 provides expected gene counts for WT control, R502W control and
R502W mavacamten-treated hearts.  This is not a direct motor assay; it is used
only to ask whether the drug has a measurable molecular effect in a disease
model.  No GEO summary conclusion is used.
"""
import pandas as pd,numpy as np,json
from scipy import stats
D='/app/data'
df=pd.read_csv(D+'/GSE326720_rsem_genes.csv.gz',low_memory=False)
df=df.rename(columns={df.columns[0]:'gene_id'})
meta=pd.read_csv(D+'/GSE326720_sample_metadata.tsv',sep='\t',dtype=str)
# map library names from descriptions
meta['library']=meta.description.str.extract(r'Library name: (.*)$')[0]
samples=[c for c in df.columns[1:] if c in set(meta.library)]
meta=meta.set_index('library').loc[samples]
counts=df.set_index('gene_id')[samples].apply(pd.to_numeric,errors='coerce')
# size factors
pos=(counts>0).all(axis=1); ref=np.exp(np.log(counts.loc[pos]).mean(axis=1)); sf=(counts.loc[pos].div(ref,axis=0)).median(axis=0); sf=sf/np.exp(np.log(sf).mean())
norm=counts.div(sf,axis=1); log=np.log2(norm+1)
# group labels
g=meta.genotype+'_'+meta.treatment.str.replace(' ', '_',regex=False)
panel={'Myh7':'ENSMUSG00000053093','Mybpc3':'ENSMUSG00000002100','Tnnt2':'ENSMUSG00000026414','Tnni3':'ENSMUSG00000035458','Actc1':'ENSMUSG00000068614','Myl2':'ENSMUSG00000013936','Myl3':'ENSMUSG00000059741','Tpm1':'ENSMUSG00000032366','Nppa':'ENSMUSG00000041616','Nppb':'ENSMUSG00000029019'}
out={'n_genes':len(counts),'n_samples':len(samples),'groups':g.value_counts().to_dict(),'size_factors':sf.to_dict(),'genes':{}}
for name,gid in panel.items():
 if gid not in log.index: continue
 v=log.loc[gid]
 groups={k:v[g==k] for k in sorted(set(g))}
 # R502W mava vs R502W control
 x=groups.get('R502W_mavacamten_2.5_mg/kg/day'); y=groups.get('R502W_control')
 res={'n':int(len(v)),'group_means':{k:float(z.mean()) for k,z in groups.items()}}
 if x is not None and y is not None:
  t,p=stats.ttest_ind(x,y,equal_var=False); u,up=stats.mannwhitneyu(x,y)
  res.update({'R502W_mava_vs_control_log2FC':float(x.mean()-y.mean()),'welch_p':float(p),'mannwhitney_p':float(up),'n_mava':len(x),'n_control':len(y)})
 out['genes'][name]=res
print(json.dumps(out,indent=2));json.dump(out,open(D+'/GSE326720_mavacamten_perturbation.json','w'),indent=2)
