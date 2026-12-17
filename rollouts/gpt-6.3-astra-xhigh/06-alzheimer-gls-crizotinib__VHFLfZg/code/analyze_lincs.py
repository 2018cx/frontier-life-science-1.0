from pathlib import Path
import json, pandas as pd, numpy as np
from scipy.stats import spearmanr, pearsonr
from scipy.spatial.distance import cosine
from statsmodels.stats.multitest import multipletests
D=Path('/app/analysis/raw/lincs');O=Path('/app/analysis/tables');O.mkdir(exist_ok=True)
meta={x['id']:x for x in json.load(open(D/'metadata_downloaded.json'))}
files={p.stem:p for p in D.glob('*.tsv')}
# A profile is CD-coefficient over 978 L1000 landmark/BING genes; preserve the actual coefficient vector.
rows=[]
for i,(id,p) in enumerate(files.items()):
 try:
  z=pd.read_csv(p,sep='\t').set_index('symbol')['CD-coefficient'];z=pd.to_numeric(z,errors='coerce').dropna();
  if len(z)<800:continue
  x=meta[id]['meta'];rows.append({'id':id,'vec':z,'pert_name':x.get('pert_name'),'pert_type':x.get('pert_type'),'cell_line':x.get('cell_line'),'time':x.get('pert_time'),'dose':x.get('pert_dose'),'cmap_id':x.get('cmap_id'),'library':meta[id].get('library')})
 except Exception as e: print('parse error',id,e)
print('parsed',len(rows),flush=True)
# Calculate inverse-perturbation score: Spearman correlation of all overlapping measured genes; negative = inverse.
# Controls: GLS perturbations, crizotinib profiles, and randomly sampled other A549 chemicals. For each crizotinib profile,
# compare against every GLS profile and against each matched control profile. Do not use a precomputed connectivity score.
allgenes=set.intersection(*[set(r['vec'].index) for r in rows]);print('common genes',len(allgenes),flush=True)
for r in rows:r['vec']=r['vec'].reindex(sorted(allgenes)).to_numpy()
g=[r for r in rows if r['pert_name']=='GLS']; c=[r for r in rows if r['pert_name']=='crizotinib']; ctl=[r for r in rows if r['pert_type']=='Chemical' and r['pert_name'] not in ('GLS','crizotinib')]
print('groups',len(g),len(c),len(ctl),flush=True)
def corr(a,b): return spearmanr(a,b).statistic
# profile means are a priori summary by perturbagen condition; report both pairwise and mean-vector score.
def pairwise(A,B):
 return np.array([corr(a['vec'],b['vec']) for a in A for b in B])
# crizotinib only at A549 (metadata selection), GLS only A549 (six). Most controls are other A549.
pg=pairwise(c,g); pc=pairwise(c,ctl); mean_g=np.mean([r['vec'] for r in g],axis=0);mean_c=np.mean([r['vec'] for r in c],axis=0)
summary={'n_parsed':len(rows),'n_common_genes':len(allgenes),'n_gls_A549':len(g),'n_crizotinib_A549':len(c),'n_control_chemicals':len(ctl),'crizotinib_vs_GLS_pairwise_mean':float(pg.mean()),'crizotinib_vs_GLS_pairwise_median':float(np.median(pg)),'crizotinib_vs_GLS_pairwise_sd':float(pg.std(ddof=1)),'crizotinib_mean_vs_GLS_mean_spearman':float(corr(mean_c,mean_g)),'crizotinib_vs_control_pairwise_mean':float(pc.mean()),'crizotinib_vs_control_pairwise_median':float(np.median(pc)),'crizotinib_vs_control_pairwise_sd':float(pc.std(ddof=1))}
# permutation: compare observed mean crizotinib-GLS similarity to random control mean similarity, with fixed c and random subsets of controls of same size as GLS.
rng=np.random.default_rng(20261217); perm=[]
for i in range(10000):
 pick=rng.choice(len(ctl),len(g),replace=False); perm.append(corr(mean_c,np.mean([ctl[j]['vec'] for j in pick],axis=0)))
perm=np.asarray(perm);summary.update({'permutation_n':len(perm),'control_mean_null_mean':float(perm.mean()),'control_mean_null_sd':float(perm.std(ddof=1)),'empirical_p_left':float((1+np.sum(perm<=summary['crizotinib_mean_vs_GLS_mean_spearman']))/(len(perm)+1)),'empirical_p_two_sided':float((1+np.sum(np.abs(perm)>=abs(summary['crizotinib_mean_vs_GLS_mean_spearman'])))/(len(perm)+1))})
# dose/time exploratory: A549 crizotinib pairwise correlation to mean GLS by each profile.
for r in c:r['corr_to_GLS_mean']=corr(r['vec'],mean_g)
rowsout=[]
for r in c:rowsout.append({k:r[k] for k in ('id','cmap_id','time','dose','corr_to_GLS_mean')})
for r in g:rowsout.append({k:r[k] for k in ('id','cmap_id','time','dose','corr_to_GLS_mean') if k in r}|{'group':'GLS'})
pd.DataFrame(rowsout).to_csv(O/'LINCS_crizotinib_vs_GLS_profile_correlations.csv',index=False)
# distribution-level table and JSON with exact profile counts and data checksums recorded earlier.
summary['pairwise_crizotinib_gls_n']=int(len(pg));summary['pairwise_crizotinib_control_n']=int(len(pc));
(O/'LINCS_connectivity_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
