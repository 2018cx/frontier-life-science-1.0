from pathlib import Path
import pandas as pd
import json, csv, re
import numpy as np
from scipy import stats
root=Path(__file__).resolve().parent.parent; out=root/'analysis/tables'
D=pd.read_csv(out/'pubchem_omeprazole_gastric_assays.csv')
selected_ids=[604278,758794,78730,78877,78888,78907,78913,79088,165460,165393,146855,25144,25148,60001,167825,165461,165465,78909,178054]
W=[]
for aid in selected_ids:
 d=D[D.aid.eq(aid)]
 if d.empty:continue
 row=d.iloc[0]
 record={'aid':aid,'assay':row.assay,'value':row['Standard Value'],'units':row['Standard Units'],'relation':row['Standard Relation'],'cid':row.PUBCHEM_CID,'sid':row.PUBCHEM_SID}
 if row.get('PubChem Standard Value')==row.get('PubChem Standard Value'):record['standardized_uM']=row['PubChem Standard Value']
 W.append(record)
w=pd.DataFrame(W); w.to_csv(out/'omeprazole_selected_assays.tsv',sep='\t',index=False)
print(w[['aid','standardized_uM','value','units','assay']].to_string(index=False))
print('acid to neutral activation half-life ratio',80.0/0.06667)
print('neutral NaK / acid gland IC50 ratio',31.6228/.50119)
print('acid-stimulated parietal-cell AP IC50 / neutral Na,K-ATPase IC50 (uM)',.370/31.6228)
print('pumps observation count',sum(w.aid.isin([604278,758794,78730,78877,78888,78907,78913])))
for aid in [78915,78916,79063,79062]:
 print('Excluded from engagement scoring; ambiguous treatment/control allocation:',D[D.aid.eq(aid)][['aid','assay','Standard Type','Standard Value','Standard Units']].to_dict('records'))
print('strong pump inhibition median/range uM (do not pool; conditions heterogeneous)')
print(w[w.aid.isin([604278,758794,78730,78877,78888,78907,78913])][['aid','standardized_uM']].to_string(index=False))
