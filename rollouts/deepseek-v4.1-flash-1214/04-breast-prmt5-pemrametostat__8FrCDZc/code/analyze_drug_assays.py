import pandas as pd,json,re,numpy as np
x=json.load(open('/app/analysis/downloads/drug/pubchem_assay_summary.json'));cols=x['Table']['Columns']['Column'];df=pd.DataFrame([r['Cell'] for r in x['Table']['Row']],columns=cols)
df['value_nM']=pd.to_numeric(df['Activity Value [uM]'],errors='coerce')*1000
# exact compound for every row is CID 90241742; direct human PRMT5 (O14744), confirmatory enzyme measurements
cellpat=r'cell(?:s)?|HCT|HCT-116|Z138|Z-138|MCF7|MDA|ZR-75|BAF|xenograft|living|viability|SDMA level|western'
direct=df[(df['Target Accession']=='O14744') & (df['Activity Outcome']=='Active') & (df['Assay Type']=='Confirmatory') & df['Assay Name'].str.contains('PRMT5',case=False,na=False) & ~df['Assay Name'].str.contains(cellpat,case=False,na=False) & df['Activity Name'].isin(['IC50','Ki','Kd']) & df.value_nM.notna()].copy()
# deduplicate rows repeated once for each protein target in a PRMT5/MEP50 complex
direct=direct.drop_duplicates(['AID','SID','Activity Name','value_nM','Assay Name'])
print('Distinct deposited direct biochemical measurements:',len(direct))
print(direct[['AID','Activity Name','value_nM','Assay Name']].sort_values(['Activity Name','value_nM']).to_string(index=False,max_colwidth=130))
for name in ['IC50','Ki','Kd']:
 z=direct[direct['Activity Name']==name].value_nM
 if len(z):print(name,'n',len(z),'median',round(z.median(),3),'IQR',tuple(round(v,3) for v in z.quantile([.25,.75])),'range',round(z.min(),3),round(z.max(),3))
# cellular downstream PRMT5 activity in breast lines deposited under same compound
cell=df[(df['Target Accession']=='O14744')&(df['Activity Outcome']=='Active')&df['Assay Name'].str.contains('MCF7|ZR-75-1',case=False,na=False)&df.value_nM.notna()].drop_duplicates(['AID','SID','Activity Name','value_nM','Assay Name'])
print('\nSelected breast-cell functional measurements')
print(cell[['AID','Activity Name','value_nM','Assay Name']].to_string(index=False,max_colwidth=180))
# independent active target assay breadth for context: distinct directly named target accessions among active confirmatory PRMT5 rows
allp=df[df['Assay Name'].str.contains('PRMT5',case=False,na=False)]
print('\nTotal compound rows naming PRMT5 in PUG summary',len(allp),'unique AIDs',allp.AID.nunique())
direct.to_csv('/app/analysis/direct_binding_inhibition_assays.csv',index=False)
