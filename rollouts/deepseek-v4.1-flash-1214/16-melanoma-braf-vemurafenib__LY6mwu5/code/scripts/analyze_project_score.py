import zipfile,csv,re
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,ttest_ind
from sklearn.metrics import roc_auc_score
# Model and mutation definitions
mods=pd.read_csv('/app/analysis/data/model_list_latest.csv.gz',low_memory=False)
mut=pd.read_csv('/app/analysis/data/mutations_summary_latest.csv.gz',low_memory=False)
mel=mods[(mods.tissue.astype(str).str.lower().eq('skin'))&(mods.cancer_type.astype(str).eq('Melanoma'))]
mel_ids=set(mel.model_id)
b=mut[mut.gene_symbol.eq('BRAF') & mut.coding.astype(str).str.lower().isin(['t','true','1'])]
v600=set(b[b.protein_mutation.eq('p.V600E')].model_id)
other=set(b[~b.protein_mutation.eq('p.V600E')].model_id)
# Require no other BRAF coding change for internal WT set.
wt=(mel_ids & set(b.model_id)) - v600
wt=set(mel[mel.mutation_data.astype(str).str.lower().isin(['true','t','1'])].model_id)-set(b.model_id)-v600
# Include known V600E even if second BRAF call.
groups={'V600E':v600 & mel_ids,'BRAF_uncalled':wt}
targets={'BRAF','MAP2K1','MAP2K2','MAPK1','MAPK3','SOS1','NRAS','KRAS','MITF'}
z=zipfile.ZipFile('/app/analysis/data/Project_Score_fitness.zip');name=next(n for n in z.namelist() if 'fold_change' in n)
with z.open(name) as f:
 rows=csv.reader((x.decode().strip() for x in f),delimiter='\t')
 model_name=next(rows);model_id=next(rows);source=next(rows);qc=next(rows);gh=next(rows)
 colmodel=dict(enumerate(model_id[3:],3)); valid={i for i in colmodel if qc[i]=='TRUE' and colmodel[i] in mel_ids}
 keep=[i for i in sorted(valid) if colmodel[i] in (groups['V600E']|groups['BRAF_uncalled'])]
 vals={};neg={};pos={};source_by_id={colmodel[i]:source[i] for i in keep}
 for row in rows:
  sym=row[1]
  if sym in targets:vals[sym]={colmodel[i]:float(row[i]) for i in keep if row[i] not in ('','NA','nan')}
  if sym=='BRAF':
   neg={colmodel[i]:[] for i in keep};pos={colmodel[i]:[] for i in keep}
  if sym.startswith('OR'):
   for i in keep:
    try:neg[colmodel[i]].append(float(row[i]))
    except:pass
  if sym.startswith('RPL') or sym.startswith('RPS'):
   for i in keep:
    try:pos[colmodel[i]].append(float(row[i]))
    except:pass
print('skin melanoma models in metadata',len(mel_ids),'V600E definitions',len(groups['V600E']),'zero coding BRAF calls',len(groups['BRAF_uncalled']))
print('actual groups', {k:len(set(vals['BRAF'])&g) for k,g in groups.items()})
for gene in targets:
 if gene not in vals:continue
 a=[];bb=[]
 for g,arr in groups.items():
  x=np.array([v for m,v in vals[gene].items() if m in groups[g]])
  if g=='V600E':a=x
  else:bb=x
  if len(x): print(g,gene,'n',len(x),'median',np.median(x),'IQR',np.percentile(x,[25,75]))
 if len(a)>1 and len(bb)>1:
  U,p=mannwhitneyu(a,bb);auc=roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(bb))],-np.r_[a,bb])
  print(gene,'V600E-WT median difference',np.median(a)-np.median(bb),'AUC for depletion/dependence',auc,'MWU p',p)
# Distance from nonessential negative-control distribution in each group.
for g,ids in groups.items():
 xx=list(set(vals['BRAF'])&ids);delts=[];pcts=[];ess_d=[]
 for m in xx:
  nv=np.array(neg[m]);braf=vals['BRAF'][m]
  if len(nv):
   delts.append(braf-np.median(nv));pcts.append(100*(nv<braf).mean())
  if pos.get(m):ess_d.append(braf-np.median(pos[m]))
 print(g,'BRAF minus OR median across lines median',np.median(delts),'BRAF percentile in OR controls median',np.median(pcts),'BRAF minus ribosomal median across lines median',np.median(ess_d))
print('source-stratified medians')
for gg,ids in groups.items():
 for srcname in sorted(set(source_by_id.values())):
  xx=[vals['BRAF'][m] for m in set(vals['BRAF'])&ids if source_by_id.get(m)==srcname]
  if xx:print(gg,srcname,len(xx),np.median(xx))
print('line-level WT group')
for m in sorted(set(vals['BRAF'])&groups['BRAF_uncalled']):
 mm=mut[(mut.model_id==m)&mut.gene_symbol.isin(['BRAF','NRAS','KRAS','MAP2K1'])]
 print(m,mods.loc[mods.model_id.eq(m),'model_name'].iloc[0], 'BRAFfit',vals['BRAF'][m],'NRASfit',vals.get('NRAS',{}).get(m), [(x.gene_symbol,x.protein_mutation) for x in mm.itertuples()])
