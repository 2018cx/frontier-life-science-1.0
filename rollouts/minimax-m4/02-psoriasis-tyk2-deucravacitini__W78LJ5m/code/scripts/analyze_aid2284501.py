import json, numpy as np, pandas as pd
x=json.load(open('/app/analysis/raw/pubchem_aid_2284501_full.json'))['PC_AssaySubmit']
R={r['tid']:r for r in x['assay']['descr']['results']}
def val(row,tid):
 for z in row['data']:
  if z['tid']==tid:
   v=z['value'];return next(iter(v.values()))
 return None
rows=[]
for row in x['data']:
 d={'sid':str(row['sid']),'cid':val(row,1),'comment':row.get('comment'),'outcome':row.get('outcome'),
    'group':val(row,4),'quality':val(row,5),'reported':val(row,6),'hill':val(row,8),
    'rep1_ic50_uM':val(row,9),'rep1_r2':val(row,10),'rep1_hill':val(row,11),
    'rep2_ic50_uM':val(row,12),'rep2_r2':val(row,13),'rep2_hill':val(row,14),
    'geometric_mean':val(row,15),'bioreplicate':val(row,16),'ic50_uM':val(row,17),
    'ci_lower_uM':val(row,18),'ci_upper_uM':val(row,19),'r2':val(row,20),'curve_class':val(row,21)}
 for i,t in enumerate(range(22,30)):
  d[f'conc_{i}']=R[t]['name'].replace('perc_inhib_conc_','');d[f'inhib_{i}']=val(row,t)
 rows.append(d)
d=pd.DataFrame(rows);d.to_csv('/app/analysis/results/pubchem_aid_2284501_raw_parsed.tsv',sep='\t',index=False)
print(d[['sid','cid','comment','group','quality','reported','rep1_ic50_uM','rep1_r2','rep2_ic50_uM','rep2_r2','bioreplicate']].to_string(index=False))
print('\nTARGET')
print(d[d.cid==134821691].T.to_string())
