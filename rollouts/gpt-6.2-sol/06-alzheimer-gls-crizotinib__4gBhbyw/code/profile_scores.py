import pathlib, pandas as pd,numpy as np,re,glob
from scipy.stats import rankdata,wilcoxon
from lincs_means import align_score,read_head,fname
raw=pathlib.Path('data/raw');tab=pathlib.Path('analysis/tables')
m=pd.read_csv(tab/'lincs_profile_metadata.tsv',sep='\t').set_index('id'); files=list((raw/'profiles').glob('*.tsv')); m=m.loc[[p.stem for p in files]].sort_index(); assert m.index.is_unique
x=pd.DataFrame({i:pd.read_csv(raw/'profiles'/(i+'.tsv'),sep='\t',index_col=0).iloc[:,0] for i in m.index}).T
lm=set(pd.read_csv(raw/'lincs2017_genes.gz',sep='\t').query('pr_is_lm == 1').pr_gene_symbol); y=x.loc[:,x.columns.isin(lm)]; m['batch']=m.cmap_id.str.split(':').str[0]; m['dose']=pd.to_numeric(m.pert_dose.str.split().str[0],errors='coerce'); print('profiles',x.shape,y.shape,m.groupby(['pert_name','pert_type']).size().to_dict(), 'GLS inferred coeff summary',x.loc[m.pert_name.eq('crizotinib'),'GLS'].describe().to_dict())
valid=m.pert_name.eq('crizotinib'); neural=m.cell_line.isin(['NPC','NEU','YH13']); print('neural annotated profiles',m.loc[valid&neural,['cmap_id','cell_line','pert_time','pert_dose']].to_dict('records'))

def median_group(v):
 return v.groupby(['cell_line','pert_time','pert_dose'],observed=True,dropna=False).value.median()
def summary(a):
 return dict(n=len(a),median=round(float(a.median()),5),negative=int((a<0).sum()),min=round(float(a.min()),5),max=round(float(a.max()),5))

sets={}
for key in sorted(list(tab.glob('sig[0-9]*.tsv'))+list(tab.glob('seaSig*.tsv'))):
 if '_drugs_' in key.name:continue
 sets[key.stem]=pd.read_csv(key,sep='\t',index_col=0).iloc[:,0].dropna()
# Score reference signature vs drug; avoid counting additional plates as independent doses.
D=[];means=read_head(fname('cpmeans'),700); print('CP mean calibration rows',len(means))
for tag,ref in sets.items():
 for mode,z in [('LM',y),('all',x)]:
  s,n=align_score(ref,z); print(tag,mode,'n genes',n,'crizotinib profiles',summary(s[valid]),'distinct cell-dose-time',summary(median_group(m[valid].assign(value=s))), 'neural',s[valid&neural].round(5).to_dict());
  ctl=means.loc[:,means.columns.intersection(z.columns)]; q,sz=align_score(ref,ctl); vv=q['crizotinib'];print('  mean comparison',round(vv,5),'inverse rank',int((q<=vv).sum()),'/',len(q),'named comparators',q.reindex(['alectinib','ceritinib','cabozantinib']).round(5).to_dict());
  D.append(m.assign(rho=s,reference=tag,genes=n,mode=mode))
pd.concat(D).to_csv(tab/'lincs_disease_scores.tsv.gz',sep='\t')
# Genetic comparison: retain only the same cell line and preserve CRISPR vs shRNA.
for mode,z in [('LM',y),('all',x)]:
 metaout=[]
 for (cell,ptype,time),g in m[m.pert_name.eq('GLS')].groupby(['cell_line','pert_type','pert_time']):
  cs=m[(m.cell_line==cell)&(m.pert_type=='Chemical')];
  if cs.empty:continue
  pair=[]
  for guide in g.index:
   s,n=align_score(z.loc[guide],z.loc[cs.index]);pair.append(s)
  A=pd.concat(pair,axis=1,keys=g.index); rs=rankdata(z.loc[g.index].to_numpy(),axis=1); GC=np.corrcoef(rs); gc=GC[np.triu_indices(len(g),1)]; ref=z.loc[g.index].median(); s,n=align_score(ref,z.loc[cs.index]);
  q=s[cs.pert_name=='crizotinib'];
  if not len(q):continue
  a=cs.assign(rho=s).groupby(['pert_name','pert_time'],observed=True).rho.median().round(5).to_dict(); perguide=A.loc[q.index].median(0).round(5).to_list(); print('GLS loss',mode,cell,ptype,time,'nGuideSignatures',len(g),'guide signed agreement median',round(np.median(gc),5),'GLS self inferred median',round(x.loc[g.index,'GLS'].median(),5),'drug',summary(q),'by time/compound',a,'guide-wise median',perguide)
  for k in A.index:
   metaout.append(dict(id=k,cell=cell,type=ptype,gene_time=time,rho=s[k],pt=cs.loc[k,'pert_name'],drug_time=cs.loc[k,'pert_time'],drug_dose=cs.loc[k,'pert_dose']))
 pd.DataFrame(metaout).to_csv(tab/f'lincs_gls_loss_scores_{mode}.tsv',sep='\t',index=False)
# Cross-drug control for off-target discrimination: compare A549 genetic fingerprints.
for design in ['shRNA','CRISPR Knockout']:
 for sym in ['GLS','ALK','MET','ROS1']:
  g=m['cell_line'].eq('A549')&m.pert_type.eq(design)&m.pert_name.eq(sym); q=valid&m.cell_line.eq('A549')&m.pert_time.eq('24 h');
  if g.sum():
   s,n=align_score(y.loc[g].median(),y.loc[q]); print('A549 genetic comparator',design,sym,'signatures',int(g.sum()),'crizotinib',summary(s))
