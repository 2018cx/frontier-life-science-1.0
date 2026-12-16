#!/usr/bin/env python3
"""Analyze primary Safety Pharmacology Database (SPD) release for chlorphenamine.
Only the primary SPD summarized curve fits and primary assay annotations are used.
ChEMBL, subscription, and DrugCentral mechanism columns in the release are deliberately ignored."""
import pandas as pd, numpy as np
RAW='/app/analysis/raw'; OUT='/app/analysis/out'
d=pd.read_csv(f'{RAW}/spd_final_summarized_activity.tsv',sep='\t',low_memory=False)
d['ic50_uM']=pd.to_numeric(d['summarized IC50'],errors='coerce')
meta=pd.read_excel(f'{RAW}/spd_supplementary_data.xlsx',sheet_name='S Data 3',header=2)
drugs=pd.read_excel(f'{RAW}/spd_supplementary_data.xlsx',sheet_name='S Data 2',header=2)
# Identity/exposure record.
rec=drugs[drugs['drugcentral struct id']==616].iloc[0]
identity=rec[['drugcentral struct id','drugcentral name','drugcentral inchikey','drugcentral smiles','rdkit:MolWt','Cmax source','Cmax tot (uM)','PPB source','PPB qualifier','PPB %','Cmax, free (uM)','number of tested assay groups','number of tested assays']].to_dict()
pd.DataFrame([identity]).to_csv(f'{OUT}/SPD_chlorphenamine_identity_exposure.tsv',sep='\t',index=False)
print('IDENTITY/EXPOSURE',identity)
# Primary HRH1 rows and assay annotations.
z=d[d['drugcentral_struct_id']==616].copy()
h=z[z.assay_group_name.str.contains('HRH1',na=False)].merge(meta[['assay group ID','preferred assay ID','assay name','Event','Format','Mode','Readout','Technology','EntrezGeneID','EntrezGeneSymbol','Protein/Target/Species']],left_on='assay_id',right_on='preferred assay ID',how='left')
h['total_Cmax_over_AC50']=rec['Cmax tot (uM)']/h.ic50_uM
h['free_Cmax_over_AC50']=rec['Cmax, free (uM)']/h.ic50_uM
h.to_csv(f'{OUT}/SPD_chlorphenamine_HRH1_primary_results.tsv',sep='\t',index=False)
print('\nPRIMARY HRH1 RESULTS')
print(h[['assay_id','assay_group_name','Mode','Readout','Technology','summarized prefix','summarized IC50','N CRC summarized','N CRC total','total_Cmax_over_AC50','free_Cmax_over_AC50']].to_string(index=False))
# Assay-wide context using only primary SPD summarized fits.
ctx=[]
for assay,val in [('HRH1 Binding',0.033),('HRH1 antagonist',0.056),('HRH1 agonist',30.0)]:
 q=d[d.assay_group_name==assay].copy(); exact=q[q['summarized prefix']=='=']
 ctx.append(dict(assay=assay,n_drugs=len(q),n_exact=len(exact),n_censored=int((q['summarized prefix']!='=').sum()),
                 n_exact_at_or_below_chlorphenamine=int((exact.ic50_uM<=val).sum()),fraction_all_at_or_below_chlorphenamine=float((exact.ic50_uM<=val).sum()/len(q)),
                 median_exact_AC50_uM=float(exact.ic50_uM.median()),q25_exact_AC50_uM=float(exact.ic50_uM.quantile(.25)),q75_exact_AC50_uM=float(exact.ic50_uM.quantile(.75))))
ctx=pd.DataFrame(ctx); ctx.to_csv(f'{OUT}/SPD_HRH1_assay_context.tsv',sep='\t',index=False)
print('\nASSAY CONTEXT')
print(ctx.to_string(index=False))
# Off-target profile from primary SPD fits.
active=z[(z['summarized prefix']=='=')&(z.ic50_uM<10)].sort_values('ic50_uM')
active.to_csv(f'{OUT}/SPD_chlorphenamine_active_assays_lt10uM.tsv',sep='\t',index=False)
print('\nACTIVE PRIMARY SPD ASSAYS <10 uM')
print(active[['assay_id','assay_group_name','summarized IC50','N CRC summarized','N CRC total']].to_string(index=False))
print('n_active',len(active),'n_assays',len(z))
# Fexofenadine context for the human allergen-chamber perturbation.
f=drugs[drugs['drugcentral name']=='fexofenadine'].iloc[0]; fz=d[d.drugcentral_struct_id==f['drugcentral struct id']]
fa=fz[(fz['summarized prefix']=='=')&(fz.ic50_uM<10)].sort_values('ic50_uM')
fh=fz[fz.assay_group_name=='HRH1 Binding'].iloc[0]
print('\nFEXOFENADINE PRIMARY SPD CONTEXT')
print('Cmax total/free uM',f['Cmax tot (uM)'],f['Cmax, free (uM)'],'HRH1 AC50',fh.ic50_uM,'ratios',f['Cmax tot (uM)']/fh.ic50_uM,f['Cmax, free (uM)']/fh.ic50_uM)
print(fa[['assay_group_name','summarized IC50']].to_string(index=False))
fa.to_csv(f'{OUT}/SPD_fexofenadine_active_assays_lt10uM.tsv',sep='\t',index=False)
