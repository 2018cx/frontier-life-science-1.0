import pandas as pd,numpy as np,re,os,json
from sklearn.metrics import roc_auc_score
from rdkit import Chem
from rdkit.Chem import Descriptors
base='/app/analysis/docking'; sel=pd.read_csv('/app/analysis/results/docking_control_selection.tsv',sep='\t')
rows=[]
for r in sel.itertuples(index=False):
 p=f'{base}/control_poses/{int(r.cid)}.pdbqt'; score=None
 if os.path.exists(p):
  for l in open(p):
   if l.startswith('REMARK VINA RESULT:'):
    score=float(l.split(':')[1].split()[0]);break
 m=Chem.MolFromSmiles(r.smiles); heavy=m.GetNumHeavyAtoms()
 rows.append({'cid':int(r.cid),'group':r.control_group,'score':score,'heavy_atoms':heavy,'mw':r.mw,'logp':r.logp,'hbd':r.hbd,'hba':r.hba,'rotb':r.rotb,'distance_to_riluzole':r.distance_to_riluzole,'score_per_heavy_atom':score/heavy if score is not None else None})
d=pd.DataFrame(rows); d.to_csv('/app/analysis/results/docking_control_scores.tsv',sep='\t',index=False)
print('missing poses',d.score.isna().sum())
for g,x in d.groupby('group'):
 print('\n',g,'n',len(x)); print(x.score.describe(percentiles=[.05,.25,.5,.75,.95]).to_string())
ril=d[d.group=='riluzole'].iloc[0]; ina=d[d.group=='inactive_matched']; act=d[d.group=='active_AID501']
print('\nriluzole',ril.to_dict())
print('inactive fraction with score <= riluzole (more negative):',(ina.score<=ril.score).mean(),'count',int((ina.score<=ril.score).sum()),'of',len(ina))
print('empirical one-sided p among matched inactives:',(1+(ina.score<=ril.score).sum())/(1+len(ina)))
print('inactive percentile rank (more negative=0):',(ina.score<ril.score).mean()*100)
# bootstrap percentile interval
rng=np.random.default_rng(20251215); boots=[]
for _ in range(20000):
 s=rng.choice(ina.score.to_numpy(),len(ina),replace=True); boots.append((s<=ril.score).mean())
print('bootstrap fraction <= riluzole 95% CI',np.quantile(boots,[.025,.975]).tolist())
print('\nmatched inactive top 10')
print(ina.sort_values('score')[['cid','score','mw','logp','heavy_atoms','distance_to_riluzole']].head(10).to_string(index=False))
print('\nactive top 10')
print(act.sort_values('score')[['cid','score','mw','logp','heavy_atoms','distance_to_riluzole']].head(10).to_string(index=False))
# classification, raw and size-normalized; lower score predicts active
for col in ['score','score_per_heavy_atom']:
 y=(d.group=='active_AID501').astype(int); x=-d[col]
 print(col,'ROC AUC active vs matched inactive',roc_auc_score(y,x))
# nearest active subset
near=act.nsmallest(10,'distance_to_riluzole')
print('\n10 nearest actives summary'); print(near[['cid','score','mw','heavy_atoms','distance_to_riluzole']].to_string(index=False))
print('nearest active score median',near.score.median(),'riluzole',ril.score)
# correlation score with size among matched inactives
from scipy import stats
print('\nmatched inactive score vs MW Pearson',stats.pearsonr(ina.score,ina.mw),'Spearman',stats.spearmanr(ina.score,ina.mw))
# all-structure riluzole and cocrystal summary
structures={'4P6G':('/app/analysis/docking/poses/4P6G_riluzole.pdbqt','/app/analysis/docking/poses/4P6G_2FZ_redock.pdbqt'),'2HHN':('/app/analysis/docking/poses/2HHN_riluzole.pdbqt','/app/analysis/docking/poses/2HHN_GNQ_redock.pdbqt'),'6YYO':('/app/analysis/docking/poses/6YYO_riluzole.pdbqt','/app/analysis/docking/poses/6YYO_Q1K_redock.pdbqt')}
srows=[]
for k,(a,b) in structures.items():
 for kind,p in [('riluzole',a),('cocrystal_ligand_redock',b)]:
  score=None
  for l in open(p):
   if l.startswith('REMARK VINA RESULT:'): score=float(l.split(':')[1].split()[0]);break
  srows.append({'structure':k,'ligand':kind,'top_score':score})
s=pd.DataFrame(srows); print('\nstructure scores'); print(s.to_string(index=False)); s.to_csv('/app/analysis/results/docking_structure_scores.tsv',sep='\t',index=False)
