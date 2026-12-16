import json,re,numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
x=json.load(open('/app/analysis/derived/tcga_xena_raw.json'))['TCGA-BRCA.star_tpm.tsv'];vals=x['values'][0]['scores'][0]
norm=[v for s,v in zip(x['samples'],vals) if re.match(r'^TCGA-.+-11',s) and v is not None]
d=pd.read_csv('/app/analysis/derived/tcga_her2_patient_level.tsv',sep='\t');hi=d.loc[d.rna_high,'log2_tpm'];lo=d.loc[~d.rna_high,'log2_tpm']
print('normals',len(norm),'median',np.median(norm),'IQR',np.quantile(norm,[.25,.75]),'range',min(norm),max(norm))
print('tumor low median',lo.median(),'tumor high median',hi.median());print('normal vs low',mannwhitneyu(norm,lo));print('normal vs high',mannwhitneyu(norm,hi))
