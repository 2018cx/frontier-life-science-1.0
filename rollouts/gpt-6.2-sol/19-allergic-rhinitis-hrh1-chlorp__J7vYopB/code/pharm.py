import json
import pandas as pd

source = pd.read_excel('spd_original.xlsx', usecols=['name','inchi_key','assay_id','assay_group_name','summarized prefix','summarized IC50','N CRC summarized','N CRC total'])
key = json.load(open('chem.json'))['PropertyTable']['Properties'][0]['InChIKey']
keys = [key, 'SOYKEARSMXGVTM-HNNXBMFYSA-N']
assays = [15226, 17008, 49102]
work = source[source.assay_id.isin(assays)].copy()
work['reported nM'] = work['summarized IC50'] * 1000
cols = ['name','assay_id','assay_group_name','summarized prefix','reported nM','N CRC summarized','N CRC total']
print('Parent identity:', key)
print(work[work.inchi_key.isin(keys) | work.name.isin(['cetirizine','levocetirizine','fexofenadine','loratadine','azelastine','histamine','mepyramine'])][cols].sort_values(['name','assay_id']).to_string(index=False))
for aid, sub in work.groupby('assay_id'):
 print('assay',aid,'endpoint rows',len(sub),'qualifiers',sub['summarized prefix'].value_counts(dropna=False).to_dict())
parent = source[source.inchi_key.eq(key) & source['summarized prefix'].eq('=')]
print('Lowest uncensored parent endpoints, in micromolar:')
print(parent.nsmallest(5,'summarized IC50')[cols[:4]+['summarized IC50','N CRC total']].to_string(index=False))
print('HRH2-to-HRH1 binding midpoint ratio',round(parent.loc[parent.assay_id.eq(13013),'summarized IC50'].iloc[0]/parent.loc[parent.assay_id.eq(49102),'summarized IC50'].iloc[0],2))
# The exposure inputs are provenance-limited metadata, not primary PK measurements.
pk = pd.read_excel('spd_4.xlsx',sheet_name='S Data 2',header=2,usecols=['drugcentral inchikey','Cmax source','Cmax tot (uM)','PPB source','PPB %'])
r=pk[pk['drugcentral inchikey'].eq(key)].iloc[0]
free=r['Cmax tot (uM)']*(1-r['PPB %']/100)
print('Exploratory exposure benchmark from metadata:',r.to_dict(), 'free nM',round(free*1000,3))
for aid in [17008,49102]:
 c=work.loc[work.inchi_key.eq(key)&work.assay_id.eq(aid),'reported nM'].iloc[0]
 print('endpoint / estimated free Cmax',aid,round(c/(free*1000),3))
