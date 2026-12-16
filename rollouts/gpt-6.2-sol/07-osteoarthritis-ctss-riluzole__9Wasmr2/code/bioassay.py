import json
from pathlib import Path
import pandas as pd
from rdkit import Chem
raw=Path('/app/data/raw')
a=json.load((raw/'AID501_description.json').open())['PC_AssayContainer'][0]['assay']['descr'];print('Target:',a['target']);print(*(s for s in a['protocol'] if ('5 uM' in s or '0.04 ug/mL' in s or 'controls (enzyme' in s or 'Calbiochem' in s)),sep='\n')
s=pd.read_csv(raw/'riluzole_pubchem_assays.csv',low_memory=False); ct=s[pd.to_numeric(s['Target GeneID'],errors='coerce').eq(1520) | s['Assay Name'].str.contains('cathepsin s',case=False,na=False)];print('riluzole assay archive AIDs',s.AID.nunique(),'CTSS rows');print(ct.to_string(index=False));
b=pd.read_csv(raw/'AID501_riluzole2.csv',skiprows=[1,2]);print('assayed identity canonical:',Chem.MolToSmiles(Chem.MolFromSmiles(b.iloc[0].PUBCHEM_EXT_DATASOURCE_SMILES))); print(b.T.to_string(header=False)); mol=Chem.SDMolSupplier(str(raw/'riluzole.sdf'))[0]; assert Chem.MolToSmiles(mol)==Chem.MolToSmiles(Chem.MolFromSmiles(b.iloc[0].PUBCHEM_EXT_DATASOURCE_SMILES))
def derive(row,i):
 pre=f'Percent inhibition #{i}'; sig=row[f'{pre} signal (FU)']; mu=row[f'{pre} control mean (FU)']; blank=row[f'{pre} blank mean (FU)']; c=row[f'{pre} control standard deviation (FU)']; d=row[f'{pre} blank standard deviation (FU)'];return 100*(mu-sig)/(mu-blank),1-3*(c+d)/(mu-blank)
for i in [1,2]:print('recomputed % inhibition and Z-factor',i,derive(b.iloc[0],i));
c=pd.read_csv(raw/'AID501_concise.csv',low_memory=False);print('concise outcomes',c['Activity Outcome'].value_counts(dropna=False).to_dict())
x=pd.read_csv(raw/'AID501_active_rows.csv',skiprows=[1,2],low_memory=False)
select=['Percent inhibition in mixture #1','Percent inhibition in mixture #2']
print('screen active rows',len(x)); print(x[select].agg(['min','median','max']).to_string());
y=x.loc[x.PUBCHEM_CID.eq(439487)].iloc[0]; z=b.iloc[0]; first=[i for i in x if i.startswith('Percent inhibition #1') and 'signal (FU)' not in i]; print('CID 439487 and riluzole first-pool control fields all match',all(y[k]==z[k] for k in first));print('CID 439487 reported and recomputed inhibition',y[select].tolist(),[derive(y,i)[0] for i in (1,2)])
