import pandas as pd,numpy as np,os
O='/app/data/derived/seaad';RAW='/app/data/raw'
keys=pd.read_csv(O+'/keys.csv'); row=pd.read_csv(O+'/row_metadata.csv')
# donor-region metadata: take first row for donor-level fields, sum nuclei/rows over subclass files
first=row.sort_values(['donor_region','source_subclass']).drop_duplicates('donor_region').copy()
agg=row.groupby('donor_region').agg(n_nuclei=('n_nuclei','sum'),n_source_rows=('n_rows','sum'),n_source_subclasses=('source_subclass','nunique')).reset_index()
meta=first.merge(agg,on='donor_region',suffixes=('_first','_total'))
# qnp
q=pd.read_excel(RAW+'/quant_neuropathology_063026.xlsx',sheet_name='Travaglini 2026 (multi-region)');q.columns=[c.strip() for c in q.columns]
q=q[(q['analysis region'].astype(str).str.lower().str.contains('grey')) & (q['brain region'].astype(str).str.upper().isin(['MEC','MTG']))]
q=q[['Donor ID','brain region','percent pTDP43 positive area','percent AT8 positive area','percent 6e10 positive area','number of pTDP43 positive cells per area','percent Iba1 positive area','percent GFAP positive area']].copy()
q.columns=['Donor ID','Brain Region','pTDP43_pct','AT8_pct','Abeta_pct','pTDP43_cells_per_area','Iba1_pct','GFAP_pct']
meta=meta.merge(q,on=['Donor ID','Brain Region'],how='left')
# donor metadata authoritative
d=pd.read_excel(RAW+'/donor_metadata_072524.xlsx');d.columns=[c.strip() for c in d.columns]
keep=['Donor ID','Age at Death','Sex','Cognitive Status','Overall AD neuropathological Change','Thal','Braak','CERAD score','LATE','RIN','PMI','APOE Genotype','Consensus Clinical Dx (choice=Alzheimers disease)','Consensus Clinical Dx (choice=Control)','Severely Affected Donor']
d=d[keep].copy();d.columns=['Donor ID','age_death','sex','cognitive_status','ADNC','Thal','Braak','CERAD','LATE_donor','RIN','PMI','APOE','clinical_AD','clinical_control','severely_affected']
meta=meta.merge(d,on='Donor ID',how='left',suffixes=('','_donor'))
# use donor metadata values, retaining h5ad values for audit
meta['LATE']=meta['LATE_donor'].fillna(meta['LATE'])
meta['ADNC']=meta['ADNC'].fillna(meta['Overall AD neuropathological Change'])
meta['age']=pd.to_numeric(meta['age_death'],errors='coerce')
meta['sex']=meta['sex'].fillna(meta['Sex'])
meta['RIN']=pd.to_numeric(meta['RIN'],errors='coerce')
meta['PMI']=pd.to_numeric(meta['PMI'],errors='coerce')
meta['pTDP43_pct']=pd.to_numeric(meta['pTDP43_pct'],errors='coerce')
meta['pTDP43_positive']=np.where(meta['pTDP43_pct'].isna(), np.nan, (meta['pTDP43_pct']>0).astype(float))
meta['LATE_positive']=meta['LATE'].astype(str).str.contains('Stage [123]')
meta['ADNC_positive']=meta['ADNC'].isin(['High','Intermediate'])
meta['ADNC_high']=meta['ADNC'].eq('High')
meta['ADNC_notAD']=meta['ADNC'].eq('Not AD')
meta['AD_TDP_positive']=meta['ADNC_positive'] & meta['LATE_positive']
meta['AD_TDP_negative']=meta['ADNC_positive'] & meta['LATE'].eq('Not Identified')
meta['control_TDP_negative']=meta['ADNC_notAD'] & meta['LATE'].eq('Not Identified')
meta['control_TDP_positive']=meta['ADNC_notAD'] & meta['LATE_positive']
meta['group4']=np.select([meta['AD_TDP_positive'],meta['AD_TDP_negative'],meta['control_TDP_positive'],meta['control_TDP_negative']],['AD_TDP+','AD_TDP-','NotAD_TDP+','NotAD_TDP-'],default='other')
meta['log_nuclei']=np.log10(meta['n_nuclei_total'].clip(lower=1))
meta.to_csv(O+'/metadata.csv',index=False)
print(meta.shape);print(meta.groupby(['Brain Region','group4']).size().to_string());print('\nLATE x ADNC');print(pd.crosstab(meta['ADNC'],meta['LATE']).to_string());print('\nqnp availability',meta.groupby('Brain Region')['pTDP43_pct'].apply(lambda s:s.notna().sum()).to_dict());print('\nmissing',meta[['Donor ID','Brain Region','pTDP43_pct','LATE','ADNC','age','sex','RIN','PMI']].isna().sum().to_dict())
