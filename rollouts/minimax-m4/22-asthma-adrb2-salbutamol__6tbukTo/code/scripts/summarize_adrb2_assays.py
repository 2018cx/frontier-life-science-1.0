#!/usr/bin/env python3
import pandas as pd
provider=pd.read_csv('analysis/results/pubchem_aid1963593_salbutamol_provider_fits.csv')
own=pd.read_csv('analysis/results/pubchem_aid1963593_constrained_fits.csv')
own4=pd.read_csv('analysis/results/pubchem_aid1963593_curve_fits.csv')
ant=pd.read_csv('analysis/results/pubchem_aid1963592_salbutamol_antagonist_mode.csv')
arr=pd.read_csv('analysis/raw/pubchem_aid485366_ADRB2_beta_arrestin.csv',low_memory=False)
print('cAMP provider: curves',len(provider),'median potency uM',provider.potency_uM.median(),'range',provider.potency_uM.min(),provider.potency_uM.max(),'median efficacy',provider.efficacy_pct.median(),'median R2',provider.ratio_fit_R2.median())
s=own[own.name=='salbutamol'];print('cAMP constrained: curves',len(s),'median EC50 uM',s.ec50_uM.median(),'range',s.ec50_uM.min(),s.ec50_uM.max(),'median R2',s.r2.median())
s4=own4[own4.name=='salbutamol'];print('cAMP unconstrained: curves',len(s4),'median EC50 uM',s4.ec50_uM.median(),'range',s4.ec50_uM.min(),s4.ec50_uM.max(),'median R2',s4.r2.median())
i=own[own.name=='isoproterenol'];print('isoproterenol constrained: curves',len(i),'median EC50 uM',i.ec50_uM.median(),'range',i.ec50_uM.min(),i.ec50_uM.max(),'median R2',i.r2.median())
print('antagonist-mode phenotypes',ant.phenotype.value_counts().to_dict())
x=arr[arr.PUBCHEM_CID.eq(2083)]
for _,r in x.iterrows(): print('beta-arrestin SID',int(r.PUBCHEM_SID),'outcome',r.PUBCHEM_ACTIVITY_OUTCOME,'top response',r['Activity at 46.10 uM'],'max response',r.Max_Response)
