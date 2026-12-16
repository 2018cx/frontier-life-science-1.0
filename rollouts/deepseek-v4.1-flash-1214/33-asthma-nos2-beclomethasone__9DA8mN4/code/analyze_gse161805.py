import gzip,numpy as np,pandas as pd,statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE161805_mat.gz'
with gzip.open(p,'rt',errors='replace') as f:lines=f.readlines()
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  if vals[0].startswith('treatment:'):treat=vals
  elif vals[0].startswith('subject/donor id:'):donor=vals
header=[x.strip('"') for x in next(l for l in lines if l.startswith('"ID_REF"')).rstrip('\n').split('\t')[1:]]
inside=False;arr=[];pids=[]
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  v=l.rstrip('\n').split('\t');pids.append(v[0].strip('"'));arr.append([float(x) for x in v[1:]])
a=np.array(arr);treat=np.array([x.replace('treatment: ','') for x in treat]);donor=np.array([x.replace('subject/donor id: ','') for x in donor])
# global differential analysis for budesonide vs control on probes; paired within donor (paired t across donors)
print('shape',a.shape,'groups',dict(zip(*np.unique(treat,return_counts=True))))
for pid in ['11724403_at','11752035_a_at','11752213_a_at']:
 x=a[pids.index(pid)];print('\nPROBE',pid)
 print(pd.DataFrame({'treat':treat,'x':x}).groupby('treat').x.agg(['count','mean','std']).to_string())
 pairs=[]
 for d in sorted(set(donor)):
  xc=x[(donor==d)&(treat=='Control (non stimulated)')];xb=x[(donor==d)&(treat=='Budesonide')];xf=x[(donor==d)&(treat=='Formoterol')];xbf=x[(donor==d)&(treat=='Budesonide + Formoterol')]
  pairs.append([xc[0],xb[0],xf[0],xbf[0]])
 for j,name in enumerate(['Budesonide','Formoterol','Budesonide + Formoterol'],1):
  tt=stats.ttest_rel(np.array(pairs)[:,j],np.array(pairs)[:,0]);print(name,'vs control effect',np.mean(np.array(pairs)[:,j]-np.array(pairs)[:,0]),'paired t',tt,'FDR none')
# paired global tests bud vs control
xc=a[:,treat=='Control (non stimulated)'];xb=a[:,treat=='Budesonide'];sd=np.std(xb-xc,axis=1,ddof=1);tstat=np.mean(xb-xc,axis=1)/(sd/np.sqrt(6));pv=2*stats.t.sf(abs(tstat),5);fdr=multipletests(pv,method='fdr_bh')[1]
print('GLOBAL bud vs control n probes',len(pv),'FDR<.05',int((fdr<.05).sum()),'FDR<.1',int((fdr<.1).sum()))
for pid in ['11724403_at','11752035_a_at','11752213_a_at']:
 idx=pids.index(pid);print('RANK',pid,'rawp',pv[idx],'FDR',fdr[idx],'rank',int((pv<pv[idx]).sum())+1,'n',len(pv))
