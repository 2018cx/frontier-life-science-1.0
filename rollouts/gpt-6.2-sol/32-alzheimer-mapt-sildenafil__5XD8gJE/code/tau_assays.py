from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem
root=Path('/app'); raw=root/'data/raw'; outputs=root/'analysis/tables';
key=Chem.MolToInchiKey(Chem.SDMolSupplier(str(raw/'sildenafil.sdf'))[0]); all_rows=[]; out=[]
for aid in [1460,1463,1468]:
 desc=json.loads((raw/f'aid_{aid}_description.json').read_text())['PC_AssayContainer'][0]['assay']['descr']; print(aid,desc['name']); print('control declarations', [s for s in desc['protocol'] if 'control' in s.lower()][:1]);
 rec=pd.read_csv(raw/f'aid_{aid}.csv').dropna(subset=['PUBCHEM_SID']); rec['PUBCHEM_SID']=rec.PUBCHEM_SID.astype(int); rec=rec.set_index('PUBCHEM_SID');
 assert rec.PUBCHEM_EXT_DATASOURCE_SMILES.map(lambda s:Chem.MolToInchiKey(Chem.MolFromSmiles(s))).eq(key).all()
 data=pd.read_csv(raw/f'aid_{aid}_doseresponse.csv').sort_values(['SID','Concentration']); all_rows.append(data)
 for sid,g in data.groupby('SID'):
  y=g.Response; c=g.Concentration; assert len(g)==c.nunique()
  values=rec.loc[sid,rec.columns.str.startswith('Activity at ')].dropna().astype(float).to_numpy(); assert np.allclose(values,y)
  out.append([aid,sid,len(y),c.min(),c.max(),y.min(),y.max(),y.iloc[-1],spearmanr(c,y).statistic]);
res=pd.DataFrame(out,columns=['AID','SID','n','min_uM','max_uM','min_pct','max_pct','at_top_dose_pct','spearman_rho']); print(res.to_string(index=False)); pd.concat(all_rows).to_csv(outputs/'tau_assay_points.tsv',sep='\t',index=False); res.to_csv(outputs/'tau_assay_summary.tsv',sep='\t',index=False,float_format='%.8g')
