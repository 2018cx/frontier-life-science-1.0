"""Compress each matrix to QC and pre-specified marker measurements. Summarize within donor."""
import gzip,sys,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.io import mmread
from scipy.stats import spearmanr,wilcoxon,rankdata
from threadpoolctl import threadpool_limits
R=Path(__file__).resolve().parent;D=R/'data';O=R/'results'
cart='ACAN COL2A1 COMP COL9A1 COL11A1 SOX9'.split();immune='PTPRC TYROBP LST1 FCER1G CD68 AIF1 CSF1R CD14 CD3D'.split();endo='PECAM1 VWF EMCN KDR'.split();cat='MMP1 MMP3 MMP13 ADAMTS4 ADAMTS5'.split();other='CTSS CTSB CTSK CTSL CTSD CTSH COL10A1 RUNX2 IL6 CCL2 CXCL8 CXCL2 PTGS2 NOS2 COL1A1 COL3A1 PRG4 CD74 HLA-DRA ACTB GAPDH RPLP0'.split();markers=cart+immune+endo+cat+other
for f in sorted(list(D.glob('GSM*_matrix.mtx.gz'))+list(D.glob('GSM462*.matrix.mtx.gz'))):
 donor=f.name.split('_')[1];target=O/(donor+'_markers.csv.gz');features=f.with_name(f.name.replace('matrix.mtx','features.tsv'));bars=f.with_name(f.name.replace('matrix.mtx','barcodes.tsv'))
 if 'GSM462' in f.name:
  donor='_'.join(f.name.split('.')[0].split('_')[-2:]);target=O/(donor+'_152.csv.gz');features=f.with_name(f.name.replace('matrix.mtx','genes.tsv'))
 if target.exists() or not bars.exists() or not features.exists():continue
 genes=pd.read_csv(features,sep='\t',header=None);names=genes[1];b=pd.read_csv(bars,sep='\t',header=None)[0];print('reading',donor,len(b),names.isin(markers).sum(),genes.iloc[0].tolist(),flush=True)
 with threadpool_limits(limits=2):
  with gzip.open(f,'rb') as stream: m=mmread(stream).tocsc()
 assert m.shape==(len(names),len(b))
 ix=pd.Index(names);df=pd.DataFrame({g:np.asarray(m[ix==g,:].sum(0)).ravel() for g in markers});df['umi']=np.asarray(m.sum(0)).ravel();df['genes']=m.getnnz(0);df['mt']=np.asarray(m[names.str.startswith('MT-').values,:].sum(0)).ravel()/df.umi;df['donor']=donor;df['barcode']=b;df.to_csv(target,index=False);del m
f104=O/'OA104_markers.csv.gz'
if not f104.exists():
 x=pd.read_csv(D/'GSE104782_allcells_UMI_count.txt.gz',sep='\t',index_col=0);meta=pd.read_excel(next(D.glob('GSE104782*.xlsx'))).set_index('Cell').loc[x.columns];z=x.reindex(markers,fill_value=0).T;z['umi']=x.sum();z['genes']=(x>0).sum();z['mt']=x[x.index.str.startswith('MT-')].sum()/z.umi;z['donor']=z.index.str.split('_').str[0];z['cluster']=meta.Cluster;z['S']=z.index.str.split('_').str[1].str.split('.').str[0];z.to_csv(f104,index_label='barcode');del x

def aggregate(t):
 return pd.Series(dict(n=len(t),CTSS=int(t.CTSS.sum()),positive=(t.CTSS>0).sum(),detect=100*(t.CTSS>0).mean(),CPM=t.CTSS.sum()*1e6/t.umi.sum(),medUMI=t.umi.median(),cat=t.cat.mean(),cart=t.cart.mean(),imm=t.imm.mean()))
def state(t):
 # Split on a marker program independent of CTSS. Control depth by contrasting cells within donor x library quintile.
 z=np.log1p(t[markers].div(t.umi,axis=0)*1e4);out={}
 for name,s in [('cat',cat),('noMMP3',[g for g in cat if g!='MMP3']),('cart',cart),('inflam',['IL6','CCL2','PTGS2','CXCL8']),('MMP13',['MMP13']),('ADAMTS5',['ADAMTS5'])]:
  v=z[s].mean(1);bins=pd.qcut(t.umi.rank(method='first'),5,labels=False);r=v.groupby(bins).rank(pct=True,method='average');high=r>.75;low=r<=.25
  if min(sum(high),sum(low))<5:continue
  for gene in ['CTSS','CTSB','GAPDH']:
   def abundance(sel):return np.log2((t.loc[sel,gene].sum()+.5)*1e6/t.loc[sel,'umi'].sum())
   out[gene+'_'+name]=abundance(high)-abundance(low)
  out['rho_'+name]=spearmanr(z.CTSS,v).statistic if z.CTSS.nunique()>1 else np.nan
 return pd.Series(out)
def perm(df):
 for k in ['CPM','detect']:
  y=df[k].to_numpy(); y=np.log2(y+.01) if k=='CPM' else y;isOA=df.index.str.startswith('oa');d=y[isOA].mean()-y[~isOA].mean();null=[]
  for subset in itertools.combinations(range(len(y)),sum(isOA)):
   mask=np.isin(np.arange(len(y)),subset);null.append(y[mask].mean()-y[~mask].mean())
  print(k,'normal/OA medians',df.loc[~isOA,k].median(),df.loc[isOA,k].median(),'difference log2CPM or pp',d,'exact p',np.mean(np.abs(null)>=abs(d)-1e-10),'LOO range',np.min([np.delete(y,i)[np.delete(isOA,i)].mean()-np.delete(y,i)[~np.delete(isOA,i)].mean() for i in range(len(y))]),np.max([np.delete(y,i)[np.delete(isOA,i)].mean()-np.delete(y,i)[~np.delete(isOA,i)].mean() for i in range(len(y))]))
if __name__!='__main__': datasets=[]
else: datasets=[('104',[f104]),('169',sorted(list(O.glob('oa*_markers.csv.gz'))+list(O.glob('normal*_markers.csv.gz'))))]
for dataset,files in datasets:
 if not files:continue
 z=pd.concat([pd.read_csv(f) for f in files],ignore_index=True);ln=np.log1p(z[markers].div(z.umi,axis=0)*1e4);z['cat']=ln[cat].mean(1);z['cart']=ln[cart].mean(1);z['imm']=ln[immune].mean(1);print('----',dataset,'n',len(z));print(z.groupby('donor').size())
 if dataset=='169':q=z.genes.between(500,7000)&(z.mt<.20)
 else:q=z.cluster.notna()
 z=z[q].copy();im=(z[immune]>0).sum(1)>=2;ec=(z[endo]>0).sum(1)>=2;c=(z[cart]>0).sum(1)>=2;strict=(z[cart]>0).sum(1)>=3
 z['type']=np.select([im,ec,c],['immune','endo','cart'],'other');z['OA']=True if dataset=='104' else z.donor.str.startswith('oa');print('QC pass',len(z));summary=z.groupby(['OA','type']).apply(aggregate,include_groups=False);print(summary.round(4).to_string());summary.to_csv(O/f'sc{dataset}_type.csv');
 z.groupby(['donor','type']).apply(aggregate,include_groups=False).to_csv(O/f'sc{dataset}_type_donor.csv')
 if dataset=='104':
  a=z.groupby('cluster').apply(aggregate,include_groups=False);print(a.round(4).to_string());print('state-level correlation',a.CPM.corr(a.cat,method='spearman'))
 for gate,mask in [('primary',c&~im&~ec),('strict',strict&(z[immune+endo].sum(axis=1)==0)),('all',np.ones(len(z),bool))]:
  y=z[mask];t=y.groupby('donor').apply(aggregate,include_groups=False);t.to_csv(O/f'sc{dataset}_{gate}.csv');print(gate,len(y),'positives',sum(y.CTSS>0))
  if gate=='primary':print(t.round(4).to_string())
  if dataset=='169' and len(t)==7:perm(t)
  if gate=='all' and dataset=='169':continue
  if dataset=='104' and gate=='primary':
   a=y.groupby(['donor','cluster']).apply(aggregate,include_groups=False);a.to_csv(O/'sc104_gated_state.csv');
   for name in ['RegC','HTC','FC','ProC']:
    v=[]
    for donor,w in y.groupby('donor'):
     sel=w.cluster==name
     if min(sum(sel),sum(~sel))<5:continue
     def lp(j):return np.log2((w.loc[j,'CTSS'].sum()+.5)/w.loc[j,'umi'].sum()*1e6)
     v.append(lp(sel)-lp(~sel))
    if v:print(name,'vs rest',len(v),np.round(v,3),np.median(v),wilcoxon(v).pvalue)
  eff=pd.DataFrame({k:state(g) for k,g in y[y.OA].groupby('donor')}).T;eff.to_csv(O/f'sc{dataset}_{gate}_state.csv');
  for k in eff:
   if not k.startswith(('CTSS','rho')) and not k.endswith('_cat'):continue
   v=eff[k].dropna().astype(float);print(k,'n',len(v),'median',round(v.median(),4),'up',sum(v>0),'p',round(wilcoxon(v).pvalue,4),'values',np.round(v.values,3) if k=='CTSS_cat' else '')
