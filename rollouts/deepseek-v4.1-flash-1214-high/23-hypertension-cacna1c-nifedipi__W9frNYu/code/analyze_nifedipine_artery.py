import pandas as pd,numpy as np
from scipy.stats import ttest_rel
p='/app/analysis/raw/flores_tamez/Flores-Tamez_dataset_package/dataset_Figure_3.csv'
d=pd.read_csv(p,header=None)
ang=d.iloc[3:7,12].astype(float).to_numpy(); nif=d.iloc[3:7,13].astype(float).to_numpy()
r=ttest_rel(nif,ang)
print('n=4 paired mesenteric arteries; normalized diameter (1 = baseline)')
print('AngII mean',ang.mean(),'nifedipine mean',nif.mean(),'paired change',np.mean(nif-ang),'SD',np.std(nif-ang,ddof=1),'t',r.statistic,'p',r.pvalue)
