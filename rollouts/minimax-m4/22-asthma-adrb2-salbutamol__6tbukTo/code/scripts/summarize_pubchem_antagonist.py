#!/usr/bin/env python3
import pandas as pd
p='analysis/raw/pubchem_aid1963592_ADRB2_antagonist.csv';d=pd.read_csv(p,low_memory=False);rows=[]
for _,r in d[d.PUBCHEM_CID.eq(2083)].iterrows():
 for rep in range(1,6):
  ph=r.get(f'Phenotype-Replicate_{rep}');pot=r.get(f'Potency-Replicate_{rep}');eff=r.get(f'Efficacy-Replicate_{rep}');curve=r.get(f'Ratio-Curve_Description-Replicate_{rep}')
  if pd.notna(ph) or pd.notna(curve): rows.append({'sid':int(r.PUBCHEM_SID),'replicate':rep,'phenotype':ph,'potency_uM':pot,'efficacy_pct':eff,'curve':curve,'overall_outcome':r.PUBCHEM_ACTIVITY_OUTCOME})
x=pd.DataFrame(rows);x.to_csv('analysis/results/pubchem_aid1963592_salbutamol_antagonist_mode.csv',index=False);print(x.to_string(index=False));print('phenotypes',x.phenotype.value_counts(dropna=False).to_dict())
