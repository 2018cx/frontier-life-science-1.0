import glob,gzip,re,os
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
base='/app/analysis/raw/geo/GSE155676'
genes=['Ptgs1','Ptgs2','Ptges','Ptger1','Ptger2','Ptger3','Ptger4']
rows=[]
for f in sorted(glob.glob(base+'/*.gz')):
 m=re.search(r'_([FM])(\d+)_(IN|IP)\.txt',f); sex,rep,assay=m.groups()
 vals={g:np.nan for g in genes}
 with gzip.open(f,'rt') as h:
  for line in h:
   parts=line.rstrip('\n').split(); key=parts[0]
   for g in genes:
    if re.search(rf'_{g}_',key): vals[g]=float(parts[1])
 rows.append({'sex':sex,'replicate':rep,'assay':'whole_DRG_input' if assay=='IN' else 'Nav1.8_TRAP','file':os.path.basename(f),**vals})
df=pd.DataFrame(rows); df['animal']=df.sex+df.replicate
df.to_csv('/app/analysis/out/gse155676_target_tpm.csv',index=False)
wide=df.pivot(index='animal',columns='assay',values=genes)
out=[]
for g in genes:
 x=np.log2(wide[(g,'Nav1.8_TRAP')]+1); y=np.log2(wide[(g,'whole_DRG_input')]+1)
 d=x-y; t,p=stats.ttest_rel(x,y)
 out.append({'gene':g,'n_pairs':len(d),'mean_TPM_input':wide[(g,'whole_DRG_input')].mean(),'mean_TPM_TRAP':wide[(g,'Nav1.8_TRAP')].mean(),'median_paired_log2FC_TRAP_vs_input':d.median(),'mean_paired_log2FC_TRAP_vs_input':d.mean(),'paired_t':t,'p':p,'n_TRAP_detected':int((wide[(g,'Nav1.8_TRAP')]>0).sum()),'n_input_detected':int((wide[(g,'whole_DRG_input')]>0).sum())})
out=pd.DataFrame(out); out['FDR']=multipletests(out.p,method='fdr_bh')[1]
out.to_csv('/app/analysis/out/gse155676_paired_target_contrasts.csv',index=False)
print(df.to_string(index=False,float_format=lambda x:f'{x:.3f}'))
print('\nPAIRED CONTRASTS')
print(out.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
