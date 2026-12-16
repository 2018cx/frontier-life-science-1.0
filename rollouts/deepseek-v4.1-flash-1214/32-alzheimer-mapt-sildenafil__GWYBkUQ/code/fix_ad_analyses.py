import os,re,gzip,io
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
OUT='/app/analysis/tables'
logf=open('/app/analysis/logs/ad_analysis.log','w')
def log(*x):s=' '.join(str(z) for z in x);print(s);logf.write(s+'\n');logf.flush()
def bh(p):return multipletests(np.asarray(p,float),method='fdr_bh')[1]
def series(f):
 meta={};tabs=[]
 with gzip.open(f,'rt',errors='replace') as h:
  head=None;rows=[];intab=False
  for l in h:
   if l.startswith('!Sample_'):
    k,rest=l.rstrip().split('\t',1);meta.setdefault(k,[]).append([x.strip('"') for x in rest.split('\t')])
   elif l.startswith('!series_matrix_table_begin'):intab=True
   elif l.startswith('!series_matrix_table_end'):
    if rows:tabs.append(pd.DataFrame(rows,columns=head));rows=[]
    intab=False
   elif intab:
    vals=[x.strip('"') for x in l.rstrip('\n').split('\t')]
    if head is None:head=vals
    else:rows.append(vals)
 return meta,tabs
def find(m,key,sub=None):
 for v in m.get(key,[]):
  if sub is None or any(sub in x for x in v):return v
 raise ValueError((key,sub))

def run132():
 meta,tabs=series('/app/data/raw/GSE132903_series_matrix.txt.gz');title=find(meta,'!Sample_title');ch=meta['!Sample_characteristics_ch1'];dx=find(meta,'!Sample_characteristics_ch1','diagnosis:');sex=find(meta,'!Sample_characteristics_ch1','Sex:');age=find(meta,'!Sample_characteristics_ch1','expired_age')
 m=pd.DataFrame({'title':title,'dx':dx,'sex':sex,'age':age});m['col']=m.title.str.replace('middle_temporal_gyrus_','',regex=False);m['AD']=(m.dx=='diagnosis: AD').astype(int);m['female']=(m.sex=='Sex: female').astype(int);m['age_y']=m.age.str.extract(r'(\d+)').astype(float)
 f='/app/data/raw/GSE132903_Non-normalized_data.txt.gz'
 with gzip.open(f,'rt') as h:ls=h.readlines()
 d=pd.read_csv(io.StringIO(''.join(ls[4:])),sep='\t',low_memory=False).set_index('ID_REF')[m.col]
 # quantile normalize each sample using scipy rankdata? Supplemental non-normalized but values mean-expression scale; use rank inverse-normal across samples (more robust), AND report raw log2
 log('### GSE132903 raw supplemental intensity/log-expression matrix')
 log('n',len(m),'AD',m.AD.sum(),'ND',(1-m.AD).sum(),'age missing',m.age_y.isna().sum());log(pd.crosstab(m.dx,m.sex).to_string())
 L=np.log2(np.maximum(d.values,0)+1);X=np.column_stack([np.ones(len(m)),m.AD,m.female,m.age_y.fillna(m.age_y.median())])
 B=np.linalg.lstsq(X,L.T,rcond=None)[0];resid=L.T-X@B;df=len(m)-X.shape[1];se=np.sqrt((resid**2).sum(0)/df)*np.sqrt(np.linalg.inv(X.T@X)[1,1]);t=B[1]/se;p=2*stats.t.sf(abs(t),df);q=bh(p)
 # normalized matrix IDs more trustworthy: use normalized series matrix table
 xp=tabs[0].set_index('ID_REF').astype(float);Ln=xp.values
 B=np.linalg.lstsq(X,Ln.T,rcond=None)[0];resid=Ln.T-X@B;se=np.sqrt((resid**2).sum(0)/df)*np.sqrt(np.linalg.inv(X.T@X)[1,1]);tn=B[1]/se;pn=2*stats.t.sf(abs(tn),df);qn=bh(pn)
 ann=pd.read_csv('/app/data/raw/GPL10558.annot.gz',sep='\t',skiprows=28,low_memory=False).set_index('ID')
 res=pd.DataFrame({'probe':xp.index,'log2FC_AD':B[1],'t':tn,'p':pn,'fdr':qn});res['symbol']=res.probe.map(ann['Gene symbol']);res['entrez']=res.probe.map(ann['Gene ID']);res=res.sort_values('p');res.to_csv(OUT+'/GSE132903_AD_vs_ND_all_probes.csv',index=False)
 mm=res[res.symbol=='MAPT'].copy();mm['mean_AD']=[Ln[list(xp.index).index(p),m.AD.values==1].mean() for p in mm.probe];mm['mean_ND']=[Ln[list(xp.index).index(p),m.AD.values==0].mean() for p in mm.probe];mm['rank_p']=mm.p.rank(method='min');mm['rank_abs_t']=mm.t.abs().rank(ascending=False,method='min');mm.to_csv(OUT+'/GSE132903_MAPT_probes.csv',index=False)
 log('MAPT probes from normalized series matrix (covariates sex+age):');log(mm[['probe','mean_AD','mean_ND','log2FC_AD','t','p','fdr','rank_p','rank_abs_t']].to_string(index=False))
 log('top 15 probes');log(res.head(15)[['probe','symbol','log2FC_AD','t','p','fdr']].to_string(index=False));log('n FDR<.05',int((res.fdr<.05).sum()),'of',len(res))
 # positive control neuronal marker check: MAPT probes co-expression with other known tau kinases (GSK3B, CDK5, MARK1, PHF1 etc)
 jj=list(xp.index).index(mm.probe.iloc[0]);r=np.corrcoef(Ln,Ln[jj])[:-1,-1]; ids=res.probe.tolist()
 log('MAPT probe correlation across 195 samples (Spearman-like Pearson of normalized): min/median/max',float(np.nanmin(r)),float(np.nanmedian(r)),float(np.nanmax(r)))
 for sym in ['GSK3B','CDK5','GSK3A','MARK1','MAP2','TUBB3','SNAP25','APP']:
  probes=res[res.symbol==sym].probe.tolist()
  if probes:log(sym,[(p,round(float(r[ids.index(p)]),3),float(res.set_index('probe').loc[p,'log2FC_AD'])) for p in probes])

def run_226():
 counts=pd.read_csv('/app/data/raw/GSE226901_counts.txt.gz',sep='\t',index_col=0);counts.index=[re.sub(r'\.\d+$','',x) for x in counts.index]
 meta,_=series('/app/data/raw/GSE226901_series_matrix.txt.gz');title=find(meta,'!Sample_title');ch=meta['!Sample_characteristics_ch1'];path=find(meta,'!Sample_characteristics_ch1','pathology:');stype=find(meta,'!Sample_characteristics_ch1','sample type:');sex=find(meta,'!Sample_characteristics_ch1','Sex:');apoe=find(meta,'!Sample_characteristics_ch1','apoe status:')
 m=pd.DataFrame({'title':title,'path':path,'stype':stype,'sex':sex,'apoe':apoe}).set_index('title').loc[counts.columns]
 m['AD']=(m.path=='pathology: AD').astype(int);m['loc']=m.stype.str.split(': ').str[-1].str.replace('GM_','',regex=False);m['donor']=m.index.str.split('_').str[0]
 log('### GSE226901 LCM spatial RNAseq');log('n',len(m),'AD',m.AD.sum(),'CTRL',int((m.path=='pathology: CTRL').sum()),'locations',m['loc'].value_counts().to_dict())
 L=np.log2(counts.values.astype(float)+1)
 log('MAPT raw counts by location:');log(pd.DataFrame({'counts':counts.loc['ENSG00000186868'].values,'log2':L[list(counts.index).index('ENSG00000186868')],'loc':m['loc'].values,'donor':m.donor.values}).groupby(['loc']).agg(n=('counts','size'),mean_counts=('counts','mean'),median_counts=('counts','median'),mean_log2=('log2','mean')).to_string())
 loc_rows=[]
 for loc in ['plaque','close','tangle']:
  D=[];dons=[]
  for d,g in m[m.AD==1].groupby('donor'):
   if loc in g['loc'].values and 'far' in g['loc'].values:
    ii=g.index[g['loc']==loc].tolist()[0];fi=g.index[g['loc']=='far'].tolist()[0]
    D.append(np.log2(counts[ii]+1)-np.log2(counts[fi]+1));dons.append(d)
  D=np.array(D);tt=stats.ttest_1samp(D,0,axis=0,nan_policy='omit');p=tt.pvalue;q=bh(p);j=list(counts.index).index('ENSG00000186868')
  loc_rows.append((loc,len(dons),D[:,j].mean(),tt.statistic[j],tt.pvalue[j],q[j]))
  if loc=='tangle':
   out=pd.DataFrame({'gene':counts.index,'mean_log2FC_vs_far':D.mean(0),'t':tt.statistic,'p':p,'fdr':q}).sort_values('p');out.to_csv(OUT+'/GSE226901_tangle_vs_far_paired.csv',index=False)
   rank=out.reset_index().loc[out.reset_index().gene=='ENSG00000186868','index'].iloc[0]+1
   log('tangle vs far MAPT rank abs-t',rank,'of',len(out),'MAPT paired diffs',list(zip(dons,np.round(D[:,j],3).tolist())))
 log('MAPT local location contrasts within donor:');log(pd.DataFrame(loc_rows,columns=['location','n_donors','MAPT_log2FC','t','p','fdr']).to_string(index=False))

def run148():
 counts=pd.read_csv('/app/data/raw/GSE148822_counts_neun.csv.gz',sep=';',index_col=0)
 meta,_=series('/app/data/raw/GSE148822_series_matrix.txt.gz');title=find(meta,'!Sample_title');ch=meta['!Sample_characteristics_ch1'];dx=find(meta,'!Sample_characteristics_ch1','clinical diagnosis:');reg=find(meta,'!Sample_characteristics_ch1','region:')
 # sample titles are bulk_Donor1OC_neun, counts columns are Donor1OC
 mp={title[i].replace('bulk_','').replace('_neun',''):(dx[i],reg[i]) for i in range(len(title)) if title[i].startswith('bulk_') and title[i].endswith('_neun')}
 cols=[c for c in counts.columns if c in mp];counts=counts[cols];ad=np.array([mp[c][0].endswith(': AD') for c in cols],float);region=np.array([mp[c][1].endswith('temporal cortex') for c in cols],float)
 L=np.log2(counts.values.astype(float)+1);X=np.column_stack([np.ones(len(cols)),ad,region]);B=np.linalg.lstsq(X,L.T,rcond=None)[0];resid=L.T-X@B;df=len(cols)-3;se=np.sqrt((resid**2).sum(0)/df)*np.sqrt(np.linalg.inv(X.T@X)[1,1]);tt=B[1]/se;p=2*stats.t.sf(abs(tt),df);q=bh(p)
 out=pd.DataFrame({'gene':counts.index,'log2FC_AD':B[1],'t':tt,'p':p,'fdr':q}).sort_values('p');out.to_csv(OUT+'/GSE148822_NeuN_bulk_AD_vs_CTRL.csv',index=False)
 j=list(counts.index).index('ENSG00000186868');row=out[out.gene=='ENSG00000186868']
 log('### GSE148822 NeuN-enriched bulk RNAseq');log('n',len(cols),'AD',int(ad.sum()),'CTRL',int((1-ad).sum()),'OTC',int(region.sum()))
 log('MAPT mean counts AD',float(counts.iloc[j,ad==1].mean()),'CTRL',float(counts.iloc[j,ad==0].mean()));log(row.to_string(index=False))

if __name__=='__main__':
 for fn in [run132,run_226,run148]:
  try:fn()
  except Exception as e:log('ERROR',fn.__name__,repr(e))
