import pandas as pd,numpy as np,json
from scipy.stats import spearmanr
p='analysis/sources/GSE321679_counts.xlsx';out={}
# HEK direct fusion transcript measurements (normalized log expression)
for sheet in ['HEK cell full BCRABL1','HEK cell BCRABL1 breakpoint']:
 d=pd.read_excel(p,sheet_name=sheet); row=d.iloc[0]; gene=row['GeneID']; vals=pd.to_numeric(row.iloc[1:],errors='coerce')
 nt=[v for k,v in vals.items() if 'NT' in k]
 tar=[v for k,v in vals.items() if 'NT' not in k]
 out[sheet]={'row':gene,'NT':[float(x) for x in nt],'targeting':[float(x) for x in tar], 'mean_NT':float(np.mean(nt)),'mean_targeting':float(np.mean(tar)),'difference':float(np.mean(tar)-np.mean(nt))}
# K562 global responses
specs=[('K562-WT NT VS T','WT Cas13 targeting vs NT'),('K562-T315I NT VS T','T315I Cas13 targeting vs NT'),('K562-WT- DMSO VS Imatinib','WT imatinib vs DMSO'),('K562-T315I-DMSO VS Imatinib','T315I imatinib vs DMSO')]
for sheet,label in specs:
 d=pd.read_excel(p,sheet_name=sheet)
 cols=d.columns[2:]
 # identify by filename pattern: NT, T, DMSO, imatinib
 ctrl=[c for c in cols if ('NT' in c and 'T315I' in c or 'NT' in c and 'WT' in c or 'DMSO' in c and 'WT' in c or 'DMSO' in c and 'T315I' in c)]
 # above catches all control types; based on sheet select string
 if 'NT VS' in sheet: ctrl=[c for c in cols if 'NT' in c]; tr=[c for c in cols if c not in ctrl]
 else: ctrl=[c for c in cols if 'DMSO' in c]; tr=[c for c in cols if c not in ctrl]
 a=d[ctrl].apply(pd.to_numeric); b=d[tr].apply(pd.to_numeric)
 delta=b.mean(1)-a.mean(1); mad=delta.abs()
 out[sheet]={'control_columns':list(ctrl),'treatment_columns':list(tr),'genes':len(d),'mean_abs_log2_difference':float(mad.mean()),'n_abs_diff_ge_1':int((mad>=1).sum()),'n_abs_diff_ge_2':int((mad>=2).sum()),'median_abs_diff':float(mad.median())}
# compare response vectors WT imatinib vs T315I imatinib, same gene order
w=pd.read_excel(p,sheet_name='K562-WT- DMSO VS Imatinib'); t=pd.read_excel(p,sheet_name='K562-T315I-DMSO VS Imatinib')
def effect(d,ctrl_string,trt_string):
 ctrl=[c for c in d.columns[2:] if ctrl_string in c];tr=[c for c in d.columns[2:] if trt_string in c]
 return d[tr].mean(1)-d[ctrl].mean(1)
ew=effect(w,'WT-DMSO','WT-imatinib');et=effect(t,'T315I-DMSO','T315I-imatinib')
ww=pd.Series(ew.values,index=w.ENSEMBL);tt=pd.Series(et.values,index=t.ENSEMBL);both=pd.concat([ww,tt],axis=1,join='inner').dropna();out['imatinib_common_genes']=len(both);out['imatinib_response_R2_WT_vs_T315I']=float(np.corrcoef(both.iloc[:,0],both.iloc[:,1])[0,1]);out['imatinib_response_spearman']=float(spearmanr(both.iloc[:,0],both.iloc[:,1]).statistic)
print(json.dumps(out,indent=2))
