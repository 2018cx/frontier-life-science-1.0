from pathlib import Path
import csv,gzip,io,re
import pandas as pd,numpy as np
from scipy.stats import binomtest,spearmanr,ttest_ind,permutation_test
r=Path('/app/data/raw'); out=Path('/app/analysis/tables')
# Fixed readouts chosen for their roles in MAPK signal feedback or early output;
# housekeeping contrasts detect shifts affecting unrelated transcripts as well.
markers=['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5']; hk=['ACTB','GAPDH','PPIA','RPLP0','TBP','HPRT1']; targets=['BRAF','MAP2K1','MAPK1'];
def get(acc,plat):
 s={}
 with gzip.open(r/(acc+'.gz'),'rt') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith('!Sample_'):
    a,*b=next(csv.reader([l],delimiter='\t'));s.setdefault(a,[]).append(b)
  v=pd.read_csv(f,sep='\t',index_col=0,comment='!').apply(pd.to_numeric,errors='coerce');v.index=v.index.astype(str)
 with gzip.open(r/(plat+'.gz'),'rt') as f:
  for l in f:
   if l.startswith('ID\t'):break
  a=pd.read_csv(io.StringIO(l+f.read()),sep='\t',usecols=['ID','Gene symbol'],dtype=str,comment='!').dropna().set_index('ID')['Gene symbol']
 a=a[a.str.fullmatch(r'[A-Za-z0-9_.-]+')];
 if acc in ['GSE20051','GSE31534','GSE50509']:v=np.log2(v.clip(lower=0)+1)
 v=v.join(a,how='inner').groupby('Gene symbol').median(numeric_only=True);tit=dict(zip(s['!Sample_geo_accession'][0],s['!Sample_title'][0]));v=v.rename(columns=tit);print(acc,plat,'samples genes range',v.shape, np.nanpercentile(v.to_numpy(),[0,25,50,75,100]).round(3).tolist(),'markers',v.index.intersection(markers).tolist())
 return v,s

def put(acc,d):
 tab=d.reindex(markers+hk+targets);print(acc,'log2 changes');print(tab.round(3).to_string());m=d.reindex(markers).median();h=d.reindex(hk).median(); print(acc,'MAPK median / negative-control median',dict(zip(m.index,zip(m.round(3),h.round(3)))));tab.to_csv(out/(acc+'_marker_deltas.csv'))
 return m

v,s=get('GSE20051','GPL571'); d=pd.DataFrame({c.removesuffix('_PLX4032_250'):v[c]-v[c.replace('_PLX4032_250','_DMSO')] for c in v if c.endswith('_PLX4032_250')});m=put('GSE20051',d);print('one sided sign exact for 250nM model-level MAPK median change',binomtest(int((m<0).sum()),len(m),.5,alternative='greater').pvalue); put('GSE20051_1000',pd.DataFrame({c.removesuffix('_PLX4032_1000'):v[c]-v[c.replace('_PLX4032_1000','_DMSO')] for c in v if c.endswith('_PLX4032_1000')}))
v,s=get('GSE24862','GPL6244'); d=pd.DataFrame({c.removesuffix('_PLX'):v[c]-v[c.replace('_PLX','_DMSO')] for c in v if c.endswith('_PLX')});d=d.T.groupby(lambda x:x.rsplit('_',1)[0]).mean().T;m=put('GSE24862',d);print('parent/resistant same-line attenuation',[(c,float(m[c]),float(m[c.split('_')[0]]),float(m[c]-m[c.split('_')[0]])) for c in m.index if '_R' in c])
v,s=get('GSE42872','GPL6244'); dd=pd.DataFrame({str(i):v[f'A375 cells 24h Vemurafenib rep{i}']-v[f'A375 cells 24h Control rep{i}'] for i in (1,2,3)});put('GSE42872',dd)
v,s=get('GSE31534','GPL570');c=v[[i for i in v if 'siRNA-CONTROL' in i]].mean(axis=1);d=pd.DataFrame({i.replace('A375 siRNA-','').replace(' 48h',''):v[i]-c for i in v if 'siRNA-' in i and 'siRNA-CONTROL' not in i});over=pd.concat([dd.mean(axis=1),d],axis=1,join='inner').dropna();cors=over.iloc[:,1:].corrwith(over.iloc[:,0],method='spearman').sort_values(ascending=False);print('A375 same gene: cross-experiment full transcriptome rank similarity',len(over),'genes',len(cors),'siRNAs top10',cors.head(10).round(4).to_dict(),'MAPK1',round(cors['MAPK1'],4),list(cors.index).index('MAPK1')+1,'MAP2K1',round(cors['MAP2K1'],4),list(cors.index).index('MAP2K1')+1);put('GSE31534',d[['MAP2K1','MAPK1','AKT1','CDK4']]);cors.to_csv(out/'A375_siRNA_rank_correlations.csv')
for acc in ['GSE99898','GSE50509']:
 v,s=get(acc,'GPL10558'); print(acc,'characteristics fields',[[i for i in set(j)][:25] for j in s.get('!Sample_characteristics_ch1',[])])
 sm=[]
 for i,c in enumerate(v.columns):
  mm=re.search(r'Patient (\d+) (Pre|EDT|Prog)\b',c,re.I)
  if not mm:continue
  g=next((j[i] for j in s['!Sample_characteristics_ch1'] if 'genotype:' in j[i]),'not reported');sm.append((i,mm[1],mm[2].lower(),c.lower(),g))
 for subset in ['edt','prog']:
  keep=[(i,p) for i,p,z,c,g in sm if z==subset and 'vemurafenib' in c and (acc=='GSE99898' or 'V600E' in g)];dsn={}
  for p in sorted(set(y for x,y in keep)):
   pre=[i for i,pa,z,c,g in sm if p==pa and z=='pre'];now=[i for i,pa in keep if p==pa];
   if pre:dsn[p]=v.iloc[:,now].mean(axis=1)-v.iloc[:,pre].mean(axis=1)
  if dsn:put(acc+'_'+subset,pd.DataFrame(dsn));print(acc,subset,'matched biopsies',[(v.columns[i],v.columns[j]) for i,p in keep for j,pa,z,c,g in sm if p==pa and z=='pre'])
  else:print(acc,subset,'no eligible pairs')
