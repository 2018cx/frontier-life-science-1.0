#!/usr/bin/env python3
import json,pandas as pd
root='/app/analysis/data/'
x=json.load(open(root+'gtex_gtex_v8_medianGeneExpression.json'))['data']
d=pd.DataFrame(x).sort_values('median',ascending=False).reset_index(drop=True); d['rank']=d.index+1
print('GTEx v8 median TPM rank of 54 tissues')
print(d[['rank','tissueSiteDetailId','median']].to_string(index=False))
for t in ['Artery_Aorta','Artery_Tibial','Artery_Coronary','Heart_Left_Ventricle','Heart_Atrial_Appendage','Esophagus_Muscularis','Colon_Sigmoid','Uterus']:
 r=d[d.tissueSiteDetailId==t].iloc[0]; print('selected',t,'rank',r['rank'],'TPM',r['median'])
# snRNA selected cell types
x=json.load(open(root+'gtex_sn_ENSG00000151067.21.json'))['data']
rows=[]
for r in x:
 for c in r['cellTypes']:
  rows.append({'tissue':r['tissueSiteDetailId'],**c})
s=pd.DataFrame(rows)
sel=s[(s.tissue.isin(['Heart_Left_Ventricle','Esophagus_Muscularis'])) & (s.cellType.isin(['Myocyte (cardiac)','Pericyte/SMC','Endothelial cell (vascular)','Myocyte (smooth muscle)']))]
print('\nGTEx snRNA pilot selected cell types')
print(sel[['tissue','cellType','count','meanWithZeros','meanWithoutZeros','numZeros']].to_string(index=False))
print('\nartery tissues present in snRNA pilot',sorted(s.tissue.unique()))
