import pandas as pd,numpy as np,re
from scipy import stats
base='/app/analysis'
d=pd.read_csv(base+'/geo/GSE38415_tables.tsv',sep='\t',low_memory=False); d['VALUE']=pd.to_numeric(d.VALUE,errors='coerce')
# platform
s=open(base+'/GPL10312_platform.txt',errors='ignore').read(); m=re.search(r'!platform_table_begin\n(.*?)!platform_table_end',s,re.S); lines=m.group(1).strip().split('\n'); p=pd.read_csv(pd.io.common.StringIO('\n'.join(lines)),sep='\t')
d=d.merge(p[['ID','miRNA_ID']],left_on='ID_REF',right_on='ID',how='left')
# metadata
d['cell']=d.title.str.extract(r'^(MCF7|MB231|SKBR3|BT474)')[0]; d['treatment']=np.where(d.title.str.endswith('wH'),'trastuzumab','control'); d['her2']=d.cell.isin(['SKBR3','BT474'])
# log2 signal already normalized; use log2 value
d['log2_signal']=d.VALUE
# effects per miRNA per cell
piv=d.pivot_table(index=['miRNA_ID','ID_REF'],columns=['cell','treatment'],values='log2_signal')
rows=[]
for idx,row in piv.iterrows():
 for cell in ['MCF7','MB231','SKBR3','BT474']:
  try: eff=row[(cell,'trastuzumab')]-row[(cell,'control')]
  except Exception: eff=np.nan
  rows.append({'miRNA':idx[0],'ID_REF':idx[1],'cell':cell,'log2_effect':eff,'her2':cell in ['SKBR3','BT474']})
e=pd.DataFrame(rows)
# difference in differences mean HER2+ minus HER2-
agg=e.groupby(['miRNA','ID_REF','her2']).log2_effect.mean().unstack('her2').reset_index(); agg['did']=agg[True]-agg[False]
print('miRNAs',e.miRNA.nunique(),'samples',d.gsm.nunique())
print('\nselected')
print(agg[agg.miRNA.str.contains('26a|30b',case=False,na=False)].sort_values('did',ascending=False).to_string(index=False))
print('\nTop positive DiD'); print(agg.sort_values('did',ascending=False).head(15).to_string(index=False))
print('\nTop negative DiD'); print(agg.sort_values('did').head(15).to_string(index=False))
# selected known miRNAs exact
for name in ['hsa-miR-26a-5p','hsa-miR-30b-5p','hsa-miR-26a','hsa-miR-30b']:
 x=agg[agg.miRNA==name]; print(name,x.to_string(index=False))
agg.to_csv(base+'/gse38415_mirna_effects.tsv',sep='\t',index=False)
