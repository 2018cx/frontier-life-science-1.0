from rdkit import Chem
from pathlib import Path
import pandas as pd,json

m=Chem.SDMolSupplier('/app/data/pubchem/chlorphenamine.sdf',removeHs=True)[0]
reference=Chem.MolToSmiles(m);assert reference=='CN(C)CCC(c1ccc(Cl)cc1)c1ccccn1'
rows=[]
for aid in [1961764,1961765,1961766,351895,86586]:
 d=pd.read_csv(f'/app/data/pubchem/a{aid}_data.csv');row=d[d.PUBCHEM_CID==2725].iloc[0]
 assert Chem.MolToSmiles(Chem.MolFromSmiles(row.PUBCHEM_EXT_DATASOURCE_SMILES))==reference
 result=dict(aid=aid,value=row['Standard Value'],unit=row['Standard Units'],result_type=row['Standard Type'],outcome=row['PUBCHEM_ACTIVITY_OUTCOME'])
 rows.append(result)
 print(result)
mj=json.load(open('/app/data/pubchem/chlorphenamine_record.json'))['PC_Compounds'][0]
keys=[p for p in mj['props'] if p['urn'].get('name') in ['IUPAC Name','Molecular Weight','Exact Mass','Monoisotopic Mass']]
print('identity checks',[(p['urn'],p.get('value')) for p in keys])
# Known single unspecified stereocentre, not a single-enantiomer binding estimate.
centers=Chem.FindMolChiralCenters(m,includeUnassigned=True)
assert centers==[(3,'?')]
Path('/app/analysis/outputs/chemical_identity.txt').write_text('CID2725 SDF canonical SMILES='+reference+' stereocentres='+repr(centers)+'\nASSAY TABLE CHEMICAL SMILES ALL MATCH AFTER CANONICALIZATION\n')

print('undefined stereocentres verified at assay record index',centers)
