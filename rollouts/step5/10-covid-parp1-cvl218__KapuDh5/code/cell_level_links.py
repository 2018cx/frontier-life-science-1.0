from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from analysis.extract_expression import MODULES

ROOT=Path('analysis/intermediate'); OUT=Path('analysis/results')
rows=[]
folder=ROOT/'infection_lung'
selected=np.load(folder/'selected_cell_log_expression.npz'); expr=selected['expression']; genes=selected['genes'].astype(str)
obs=pd.read_csv(folder/'cell_metadata.csv.gz',keep_default_na=False)
idx={g:i for i,g in enumerate(genes)}
modules={k:[g for g in v if g in idx] for k,v in MODULES.items()}
modules['parthanatos_associated']=[g for g in modules['parthanatos_associated'] if g!='PARP1']
scores={k:expr[:,[idx[g] for g in v]].mean(1) for k,v in modules.items() if v}
parp1=expr[:,idx['PARP1']]
wa1=obs['virus_strain'].astype(str)=='WA1'
for cell_type, cell_obs in obs[wa1].groupby('cell_type'):
    if len(cell_obs)<50: continue
    indices=cell_obs.index.to_numpy()
    for module in ['parthanatos_associated','regulated_cell_death','antiviral_interferon','inflammation','ifn_gamma']:
        if module not in scores: continue
        rho=stats.spearmanr(parp1[indices],scores[module][indices]).statistic
        rows.append({'analysis':'infection_wa1_cell_level','cell_type':cell_type,'feature':module,'n':len(indices),'spearman_rho_PARP1_vs_module':float(rho),'parp1_detection_fraction':float((parp1[indices]>0).mean())})
pd.DataFrame(rows).to_csv(OUT/'infection_parp1_coexpression.csv',index=False)

folder=ROOT/'lethal_lung'
logcpm=np.load(folder/'pseudobulk_logcpm.npy'); genes=np.load(folder/'gene_symbols.npy').astype(str); meta=pd.read_csv(folder/'pseudobulk_metadata.csv',keep_default_na=False)
idx={g:i for i,g in enumerate(genes)}
modules={k:[g for g in v if g in idx] for k,v in MODULES.items()}
modules['parthanatos_associated']=[g for g in modules['parthanatos_associated'] if g!='PARP1']
scores={k:logcpm[:,[idx[g] for g in v]].mean(1) for k,v in modules.items() if v}
parp1=logcpm[:,idx['PARP1']]
rows=[]
for cell_type, cell_meta in meta[meta['disease']=='COVID-19'].groupby('cell_type_intermediate'):
    if len(cell_meta)<10: continue
    indices=cell_meta.index.to_numpy()
    for module in ['parthanatos_associated','regulated_cell_death','antiviral_interferon','inflammation','ifn_gamma']:
        if module not in scores: continue
        rho=stats.spearmanr(parp1[indices],scores[module][indices]).statistic
        rows.append({'analysis':'lethal_covid_donor_level','cell_type':cell_type,'feature':module,'n_donors':len(indices),'spearman_rho_PARP1_vs_module':float(rho)})
pd.DataFrame(rows).to_csv(OUT/'lethal_parp1_coexpression.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
