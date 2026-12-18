#!/usr/bin/env python3
from pathlib import Path
import json,pandas as pd,numpy as np
ROOT=Path('/app');raw=ROOT/'data/raw/pubchem';out=ROOT/'analysis/tables';out.mkdir(exist_ok=True)
# Compound identity is checked against actual SMILES in a separate structural script.
cids={'mitapivat':59634741}
j=json.loads((raw/'cid59634741_assaysummary.json').read_text())
cols=j['Table']['Columns']['Column']
rows=[]
for r in j['Table']['Row']:
 d=dict(zip(cols,r['Cell']))
 if d['Target Accession'] in ['P30613','P14618']:
  d['Value_uM']=float(d['Activity Value [uM]']);rows.append(d)
a=pd.DataFrame(rows);a.to_csv(out/'mitapivat_PKLR_PKM2_PubChem_rows.csv',index=False)
print(a.to_string(index=False))
# Record-level biochemical evidence; not concentration-response replicates.
a1=json.loads((raw/'1696504_data.json').read_text())['PC_AssaySubmit'];ac=a1['data'][0]
assert ac['sid']==404648368
print('A1696504 AC50 micromolar',ac)
# Side verification of CID mapping comes directly from CID-indexed table (not search titles).
matched=a[(a.AID=='2061040')&(a.CID=='59634741')].Value_uM.iloc[0]
pk2=a[(a.AID=='2061039')&(a.CID=='59634741')].Value_uM.iloc[0]
pkm2ac50=a[(a.AID=='1881889')&(a.CID=='59634741')].Value_uM.iloc[0]
print('Human assay EC50s',matched,pk2,'PKLR PKM2 ratio PKM2/PKLR',pk2/matched,'nM PKLR',1000*matched,'nM PKM2',1000*pk2)
print('P14618 AC50 one assay nM',1000*pkm2ac50)
# Raw assay design; print substrate error rather than silently correcting it.
for aid in [2061040,2061039]:
 d=json.loads((raw/f'{aid}_description.json').read_text())['PC_AssayContainer'][0]['assay']['descr'];print('DESIGN',aid,d['description'])
# Contradictory entry cannot be relabeled intelligibly because it lacks coherent IC50/EC50 context.
print('CONTRADICTION A2129039 provides 0.02uM IC50 for PKM2, whereas others provide PKM2 activation; original raw assay has only review-level summary. Not used as inhibition evidence.')
for aid in [2129039,2090604,2129049]:
 d=json.loads((raw/f'{aid}_data.json').read_text())['PC_AssaySubmit']
 print('PKM2 DATA',aid,d['data'])
summary=pd.DataFrame([
 {'AID':1696504,'protein':'PKR (P30613)','CID':59634741,'measure':'AC50','value_uM':.029,'observation':'spectrophotometric recombinant N-terminal His6-PKR','source':'PubChem numerical row'},
 {'AID':2061040,'protein':'PKLR (P30613)','CID':59634741,'measure':'EC50','value_uM':.0321,'observation':'coupled ATP-production luminescent assay; 5pM enzyme; 10min drug','source':'patent-numerical row in PubChem'},
 {'AID':1881889,'protein':'PKM2 (P14618)','CID':59634741,'measure':'EC50','value_uM':.037,'observation':'summary AC50-like activation value for PKM2','source':'PubChem numerical row'},
 {'AID':2061039,'protein':'PKM2 (P14618)','CID':59634741,'measure':'EC50','value_uM':.321,'observation':'same design and source as paired PKLR assay','source':'pubchem numerical row'},
])
summary.to_csv(out/'mitapivat_selected_biochemical_measurements.csv',index=False)
print('CAVEAT no dose-response measurements, replicates, CI, error bars or inactive ligand controls in these one-compound entries; cannot independently recompute EC50.')
