import pandas as pd,numpy as np,pathlib
from bulk import tab,raw,print_fit
from statsmodels.stats.multitest import multipletests
R=np.random.default_rng(120321)
s=pd.read_csv(tab/'lincs_disease_scores.tsv.gz',sep='\t'); s=s[(s.pert_name=='crizotinib')&(s['mode']=='LM')]; print('matched IDs',s.id.nunique(), 'cells',s.cell_line.nunique(), 'ncid',s.pubchem_id.value_counts().to_dict()); print('condition fields',s.pert_time.unique(),s.pert_dose.nunique());
for ref,g in s.groupby('reference'):
 med=g.groupby(['cell_line','pert_time','pert_dose']).rho.median().groupby('cell_line').median(); B=np.median(R.choice(med, (10000,len(med)),replace=True),axis=1); print(ref,'equal-cell median',med.median(),'bootstrap CI',np.quantile(B,[.025,.975]),'n cell',len(med),'neural scores',g[g.cell_line.isin(['NEU','NPC'])][['cell_line','rho']].to_dict('records'))
for c in ['Astrocyte','L4-IT','Immune','Oligodendrocyte']:
 z=pd.read_csv(tab/(c+'_donor_region.tsv'),sep='\t')
 z=z[z.groupby('donor').region.transform('size')>1]; ps=[]
 for stage in ('CPS_Local','CPS_Local_ABeta','CPS_Local_pTau'):
  r=print_fit(c+' '+stage,z,f'GLS ~ {stage} + C(donor) + C(region) + rin',stage,'donor'); ps.append(r.pvalues[stage])
 print('local p by metric',c,ps)
