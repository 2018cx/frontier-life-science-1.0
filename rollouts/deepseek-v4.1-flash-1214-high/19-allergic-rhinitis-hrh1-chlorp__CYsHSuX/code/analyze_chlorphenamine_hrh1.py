import pandas as pd,numpy as np,math
p='/app/analysis/data/spd_MOESM4.xlsx'
d=pd.read_excel(p,sheet_name='S Data 1',header=2)
c=d[d.name.str.lower().eq('chlorphenamine')].copy()
hr=c[c.assay_group_name.isin(['HRH1 Binding','HRH1 antagonist','HRH1 agonist'])]
cols=['name','assay_id','assay_group_name','summarized prefix','summarized IC50','N CRC summarized','combined_Cmax_uM','combined_free_Cmax_uM','free_cmax_margin']
print(hr[cols].to_string(index=False))
r=hr.set_index('assay_group_name'); ic_bind=float(r.loc['HRH1 Binding','summarized IC50']); ic_ant=float(r.loc['HRH1 antagonist','summarized IC50']); ctot=float(r.loc['HRH1 antagonist','combined_Cmax_uM']); cfree=float(r.loc['HRH1 antagonist','combined_free_Cmax_uM'])
print('free from total*0.285',ctot*(1-.715),'free/total',cfree/ctot)
print('free Cmax/functional IC50',cfree/ic_ant,'functional IC50/free Cmax',ic_ant/cfree)
print('equilibrium inhibition at free Cmax with Hill=1',cfree/(cfree+ic_ant))
print('free concentrations hill1 50%,90%',ic_ant,9*ic_ant)
# closest measured non-HRH1 IC50s
z=c[(~c.assay_group_name.str.startswith('HRH1')) & c['summarized IC50'].notna()].sort_values('summarized IC50')
print('\nclosest non-HRH1 measurements')
print(z[['assay_group_name','summarized prefix','summarized IC50','free_cmax_margin']].head(8).to_string(index=False))
hr.to_csv('/app/analysis/chlorphenamine_hrh1_measurements.csv',index=False)
