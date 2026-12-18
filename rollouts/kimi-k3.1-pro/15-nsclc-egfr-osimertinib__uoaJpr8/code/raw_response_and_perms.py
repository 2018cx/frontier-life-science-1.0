from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
raw=Path('/app/analysis/raw');out=Path('/app/analysis/results')
# Proper leave-normalization-out statistical test on raw fitted curves.
fits=pd.read_csv(out/'GDSC_osimertinib_model_genotypes.tsv',sep='\t')
fits=fits
ns=pd.read_csv('/app/analysis/results/GDSC_osimertinib_model_genotypes.tsv',sep='\t')
models=pd.read_csv(raw/'CMP_model_list_20261013.csv')
ns=ns.merge(models[['model_id','cancer_type','cancer_type_detail']],on='model_id',suffixes=('','_meta'),how='left')
ns=ns[ns.cancer_type.eq('Non-Small Cell Lung Carcinoma')]
status=ns[(ns['class']!='noncanonical')]
b=ns[ns['class']=='noncanonical'].LN_IC50
rng=np.random.default_rng(96)
print('Group logIC50 is positive mean - control mean')
print('canonical group size',len(status),'noncanonical',len(b))
for label,g in status.groupby('class'):
 n=len(g)
 null=np.array([b.sample(n,replace=True,random_state=int(i)).mean()-b.sample(len(b)-n,replace=True,random_state=int(i+100)).mean() for i in range(5000)])
 obs=g.LN_IC50.mean()-b.mean()
 print(label,'observed separation',obs,'n',n,'permuted negative controls P(mean <= obs)',(null<=obs).mean(), 'floor', (1+(null<=obs).sum())/5001)
# Fisher group by <0.1 uM or complete within-range curve; only preset threshold & all models
resp=ns[ns.activating.fillna(False)];ctl=ns[~ns.activating.fillna(False)]
for threshold in [0.01,0.1]:
 tab=np.array([[sum(resp.LN_IC50<np.log(threshold)),sum(resp.LN_IC50>=np.log(threshold))],[sum(ctl.LN_IC50<np.log(threshold)),sum(ctl.LN_IC50>=np.log(threshold))]])
 print('threshold',threshold,'uM table',tab,'Fisher less',stats.fisher_exact(tab,alternative='less'))
# Raw matched LSF averages; six-well left zero control contrast.
raw=pd.read_csv(out/'GDSC2_raw_plate_normalized.tsv',sep='\t')
sel=raw[raw.CELL_LINE_NAME.isin(['PC-14','NCI-H1650','NCI-H1975','HCC-827','A549'])]
summary=sel.groupby(['CELL_LINE_NAME','SANGER_MODEL_ID','BARCODE']).apply(lambda x: pd.Series({'AUC_raw': np.trapz(x.sort_values('CONC').normalized_to_DMSO,x=np.log10(x.sort_values('CONC').CONC))/(np.log10(x.CONC.max())-np.log10(x.CONC.min())), 'nc_well_COUNT':np.mean(x.n_vehicle_wells)}),include_groups=False).reset_index()
print('\nraw GDSC normalized integrated curve area (higher=more kill)')
print(summary.groupby(['CELL_LINE_NAME','SANGER_MODEL_ID']).AUC_raw.describe().to_string())
summary.to_csv(out/'GDSC_raw_AUC_screenAverages.tsv',sep='\t',index=False)
