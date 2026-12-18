import pandas as pd
from pathlib import Path
paths=sorted(Path('/app/analysis/geo').glob('GSM*_gene_counts.txt.gz'))
cs=[];ms=[]
for p in paths:
 d=pd.read_csv(p,sep='\t',header=None,names=['ID','unstranded','opposite_reverse','same_forward']).set_index('ID')
 sid=p.name.split('_')[0];cell='MCF7' if 'MCF-7' in p.name else 'T47D';cond='siNG' if 'siNG' in p.name else 'siPRMT5';rep=int(p.stem.split(cond)[1][1])
 cs.append(d.same_forward.rename(sid));ms.append((sid,cell,cond,rep))
d=pd.concat(cs,axis=1);m=pd.DataFrame(ms,columns=['sample','cell','condition','rep']).set_index('sample').loc[d.columns];print('DIM',d.shape);print('META',m.to_string());print('LIBRARY_READS',d.sum().to_string())
print('TARGET_ACCESSIONS',d.index[d.index.str.startswith(('NM_006109','NM_000321','NM_000258'))].tolist())
for acc in d.index[d.index.str.startswith(('NM_006109','NM_000321','NM_000258'))]:
 print('\nTARGET',acc);print(d.loc[acc].to_string())
 cpm=(d/d.sum()*1e6);log=cpm.loc[acc].map(__import__('numpy').log2)
 for cell in ['MCF7','T47D']:
  x=m[(m.cell==cell)&(m.condition=='siNG')].index;y=m[(m.cell==cell)&(m.condition=='siPRMT5')].index
  print(cell,'control logCPM',log[x].round(3).tolist(),'pert logCPM',log[y].round(3).tolist(),'lfc logCPM minus',round(log[y].mean()-log[x].mean(),3),'wellch_p',__import__('scipy').stats.ttest_ind(log[y],log[x],equal_var=False).pvalue)
print('RB1_COUNTS');rb=d.loc[d.index.str.startswith('NM_000321')];print(rb.to_string())
print('PRMT5_IDENTIFIERS',d.index[d.index.str.startswith('NM_006109')].tolist())
