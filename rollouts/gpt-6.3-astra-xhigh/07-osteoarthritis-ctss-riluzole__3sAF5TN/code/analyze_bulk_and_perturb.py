"""Patient-paired lesion analysis and two vehicle-controlled riluzole contrasts."""
from pathlib import Path
import gzip,csv,re,json
from itertools import product,combinations
import pandas as pd,numpy as np
from scipy.stats import wilcoxon,rankdata,spearmanr
from scipy.optimize import linear_sum_assignment
R=Path(__file__).resolve().parent;D=R/'data';O=R/'results'
def matrix(gse):
 p=D/f'GSE{gse}_series_matrix.txt.gz';m=pd.read_csv(p,sep='\t',comment='!',index_col=0)
 with gzip.open(p,'rt') as f: titles=next(row[1:] for row in csv.reader(f,delimiter='\t') if row and row[0]=='!Sample_title')
 return m,titles
def annot(gpl):
 with gzip.open(D/f'GPL{gpl}.annot.gz','rt',errors='replace') as h: return {l.split('\t')[0]:l.split('\t')[2] for l in h if l.startswith('ILMN_')}
def qn(m):
 a=m.to_numpy(dtype=float);assert np.isfinite(a).all();avg=np.sort(a,axis=0).mean(1);r=rankdata(a,axis=0)-1
 return pd.DataFrame(np.interp(r,np.arange(len(a)),avg),index=m.index,columns=m.columns)
def ci(x):
 return np.round(np.percentile(np.random.default_rng(17).choice(x,size=(20000,len(x))).mean(1),[2.5,97.5]),4)
def pcorr(x,y):return spearmanr(x,y).statistic
cat=['MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5']
probe='ILMN_1743032';amap=annot(6947);assert [k for k,v in amap.items() if v=='CTSS']==[probe]==[k for k,v in annot(10558).items() if v=='CTSS']
m,titles=matrix(57218);raw=pd.read_csv(D/'GSE57218_Non-normalized_data.txt.gz',sep='\t',index_col=1).loc[m.index];x=raw.filter(regex='_expression$');det=raw.filter(regex='_detectionP$');assert m.index.equals(x.index)
# Map chip columns by genome-wide agreement with the matched series matrix. Verify each also has a unique best match.
def resids(a):
 v=a.rank().values;return v-v.mean(1,keepdims=True)
r=np.corrcoef(resids(x).T,resids(m).T)[:x.shape[1],x.shape[1]:];idx,order=linear_sum_assignment(-r);print('array match',len(idx),'same column',sum(idx==order),'rank-residual r min/median',r[idx,order].min(),np.median(r[idx,order]),'argmax agreement',sum(r.argmax(1)==order));assert np.all(r.argmax(1)==order)
mapdf=pd.DataFrame(dict(raw=x.columns,gsm=m.columns[order],title=np.array(titles)[order],match_r=r[idx,order]));mapdf.to_csv(O/'gse57218_sample_map.csv',index=False);x.columns=det.columns=mapdf.title;m.columns=titles
joints=sorted(set(t.rsplit('_',1)[0] for t in titles if t.endswith('_OA')));affected=[j+'_OA' for j in joints];preserved=[j+'_Preserved' for j in joints];assert len(affected)==len(preserved)
print('detect p<.05 CTSS, lesion,preserved',[(det.loc[probe,g]<.05).sum() for g in [affected,preserved]],'out of',len(joints))
paired_summary=[]
for name,dat in [('own log2 QN',np.log2(qn(x))),('deposited VST',m)]:
 diff=dat[affected].values-dat[preserved].values;df=pd.DataFrame(diff,index=dat.index.map(amap),columns=joints).groupby(level=0).mean().loc[['CTSS',*cat,'ACAN','COL2A1','PTPRC']].T
 df.to_csv(O/('paired_'+name+'.csv'));df['cat_mean']=df[cat].mean(1);print(name,'difference mean, CI, median, n up, paired Wilcoxon p, rho with CTSS')
 for gene,v in df.items():
  paired_summary.append(dict(matrix=name,gene=gene,n_pairs=len(v),mean=v.mean(),median=v.median(),positive_pairs=int(sum(v>0)),wilcoxon_exact_p=wilcoxon(v).pvalue,spearman_with_CTSS=pcorr(df.CTSS,v)))
  print(gene,round(v.mean(),5),ci(v),round(v.median(),5),sum(v>0),round(wilcoxon(v).pvalue,6),round(pcorr(df.CTSS,v),4))
pd.DataFrame(paired_summary).to_csv(O/'gse57218_paired.csv',index=False,float_format='%.6g')
# Raw Illumina signals. Use exact permutation of the three labels among six.
x=pd.read_csv(D/'GSE96653_non_normalized.txt.gz',sep='\t',index_col=0);v=np.log2(qn(x.filter(regex='AVG_Signal$')).loc[probe]);assert x.loc[probe,'SYMBOL']=='CTSS';print('GSE96653 CTSS',v.round(4).to_dict(),'detP',x.filter(regex='Detection Pval').loc[probe].round(4).values)
from scipy.stats import permutation_test
print('GSE96653 log2 difference and two sided exact p',v.iloc[3:].mean()-v.iloc[:3].mean(),permutation_test((v.iloc[3:].values,v.iloc[:3].values),lambda a,b:a.mean()-b.mean(),n_resamples=np.inf).pvalue)
# Align Ensembl gene by stable ID. Only 9 pairs are documented in GEO metadata.
j=json.load(open(D/'P25774.json'));ens=next(pr['value'].split('.')[0] for a in j['uniProtKBCrossReferences'] if a['database']=='Ensembl' for pr in a['properties'] if pr['key']=='GeneId');df=pd.read_csv(D/'GSE309506_Riluzole_treatment_raw_counts.txt.gz',sep='\t',index_col=0);df.index=df.index.str.split('.').str[0];assert (df.index==ens).sum()==1
text=gzip.open(D/'GSE309506_family.soft.gz','rt').read();print('GSE309506',ens,df.shape,'GSM titles',len(re.findall('!Sample_title',text)),'donors',sorted(set(re.findall(r'!Sample_title = .*donor (\d+)',text))))
for n in [9,10]:
 mat=df.iloc[:,:2*n];pos=mat.loc[mat.min(1)>0];sf=pos.div(np.exp(np.log(pos).mean(1)),axis=0).median();y=np.log2(mat.loc[ens]/sf+.5);d=y.values[1::2]-y.values[::2];print(n,'raw',mat.loc[ens].values,'d',np.round(d,3),'mean/CI',d.mean(),ci(d),'median',np.median(d),'signed rank',wilcoxon(d).pvalue,'leave-one-out min/max',min((sum(d)-d)/(n-1)),max((sum(d)-d)/(n-1)))
 pd.DataFrame(dict(donor=range(1,n+1),DMSO=mat.loc[ens].values[::2],treated=mat.loc[ens].values[1::2],delta=d)).to_csv(O/f'gse309506_{n}pairs.csv',index=False)
