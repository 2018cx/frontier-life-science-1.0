import pandas as pd,numpy as np,numpy as np,pathlib
from scipy import stats
from statsmodels.stats.multitest import multipletests
root=pathlib.Path('/app/analysis/geo')
headers=pd.read_csv(next(root.glob('*gene_counts.txt.gz')),sep='\t',nrows=0).columns.tolist();print('STAR_HEADERS',headers)
allcount=[];summary=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 name=f.name;rowid=name.split('_')[0];cell='MCF7' if 'MCF-7' in name else 'T47D';cond='siNG' if 'siNG' in name else 'siPRMT5';rep=int(name.split(f'_{cond}')[1].split('_')[0])
 d=pd.read_csv(f,sep='\t',skiprows=4,names=['TranscriptID','unstranded','opposite_reverse','same_forward'])
 d=d.set_index('TranscriptID').same_forward.rename(rowid)
 summary.append({'sample':rowid,'cell':cell,'condition':cond,'replicate':rep});allcount.append(d)
 print(rowid,'unmapped',d['N_unmapped'],'first5',d.drop([x for x in d.index if x.startswith('N_')]).head().to_dict())
counts=pd.concat(allcount,axis=1);met=pd.DataFrame(summary).set_index('sample').loc[counts.columns];met.to_csv(root/'sample_groups.csv');counts.to_csv(root/'unstranded_or_same_strand_raw.csv')
print('VALID_ROWS',len(counts));print(counts.head());
print('assigned_same_forward',counts.sum().to_string())
cpm=np.log2(counts/counts.sum()*1e6+1);cpm.to_csv(root/'log2cpm_all.csv')
for cell in met.cell.unique():
 ctrl=met[(met.cell==cell)&(met.condition=='siNG')].index.tolist();si=met[(met.cell==cell)&(met.condition=='siPRMT5')].index.tolist()
 lfc=cpm[si].mean(axis=1)-cpm[ctrl].mean(axis=1)
 print('CELL',cell,'CONTROLS',ctrl,'PERTURB',si)
 print('PRMT5_counts',counts.loc[counts.index.str.startswith(('NM_006109','NM_005153','NM_017438','NM_000321','NM_006982','NM_017417'))].to_string())
 print('PRMT5_sums',counts.loc[counts.index.str.startswith(('NM_006109',)),ctrl+si].sum(axis=0))
 print('LIBRARY_QC',np.around(cpm.quantile(.25).to_numpy(),3).tolist())
 for acc in ['NM_000321','NM_001198','NM_000593','NM_000061','NM_001024465','NM_000593']:
  if acc in counts.index:print('TRANSCRIPT',acc,counts.loc[acc].to_dict())
 rows=[]
 for key in ctrl+si:
  for idx in counts.index[counts.index.str.startswith(('NM_006109','NM_000321','NM_000258','NM_000593'))]:
   rows.append({'sample':key,'cell':cell,'condition':met.loc[key,'condition'],'transcript':idx,'counts':counts.loc[idx,key]})
 res=pd.DataFrame(rows);res.to_csv(root/(cell+'_marker_counts.csv'),index=False);print('MARKERS',res.to_string(index=False))
