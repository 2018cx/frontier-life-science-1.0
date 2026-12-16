import pandas as pd, numpy as np, json, os
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
p='/app/analysis/data/pubchem_AID501/501.csv'
d=pd.read_csv(p,low_memory=False)
d=d[d.PUBCHEM_ACTIVITY_OUTCOME.isin(['Active','Inactive'])].copy()
d['PUBCHEM_CID']=pd.to_numeric(d.PUBCHEM_CID,errors='coerce')
d=d.dropna(subset=['PUBCHEM_CID','PUBCHEM_EXT_DATASOURCE_SMILES'])
d['PUBCHEM_CID']=d.PUBCHEM_CID.astype(int)
d=d.drop_duplicates('PUBCHEM_CID')
def desc(smiles):
 m=Chem.MolFromSmiles(smiles)
 if m is None:return None
 return [Descriptors.MolWt(m),Crippen.MolLogP(m),Lipinski.NumHDonors(m),Lipinski.NumHAcceptors(m),Lipinski.NumRotatableBonds(m),rdMolDescriptors.CalcNumAromaticRings(m),rdMolDescriptors.CalcFractionCSP3(m),Chem.GetFormalCharge(m),sum(a.GetAtomicNum()==9 for a in m.GetAtoms())]
cols=['mw','logp','hbd','hba','rotb','arom_rings','fsp3','formal_charge','fluorine_count']
rows=[]
for cid,smi,outcome in d[['PUBCHEM_CID','PUBCHEM_EXT_DATASOURCE_SMILES','PUBCHEM_ACTIVITY_OUTCOME']].itertuples(index=False):
 v=desc(smi)
 if v is not None: rows.append((cid,smi,outcome,*v))
x=pd.DataFrame(rows,columns=['cid','smiles','outcome']+cols)
for c in cols: x[c]=pd.to_numeric(x[c],errors='coerce').astype(float)
x=x.dropna(subset=cols)
x.to_csv('/app/analysis/results/AID501_descriptor_table.tsv',sep='\t',index=False)
r=x[x.cid.eq(5070)].iloc[0]
features=['mw','logp','hbd','hba','rotb','arom_rings','fsp3','formal_charge','fluorine_count']
mu=x[features].mean(); sd=x[features].std().replace(0,1)
z=(x[features]-mu)/sd; zr=(r[features]-mu)/sd
x['distance_to_riluzole']=np.sqrt((((z-zr)**2).sum(axis=1)).to_numpy(dtype=float))
inactive=x[(x.outcome=='Inactive')&(x.cid!=5070)].sort_values('distance_to_riluzole').head(50)
active=x[x.outcome=='Active'].sort_values('distance_to_riluzole')
sel=pd.concat([pd.DataFrame([r]),inactive,active],ignore_index=True)
sel['control_group']=['riluzole']+['inactive_matched']*len(inactive)+['active_AID501']*len(active)
sel.to_csv('/app/analysis/results/docking_control_selection.tsv',sep='\t',index=False)
print('valid unique',len(x),'inactive',sum(x.outcome=='Inactive'),'active',sum(x.outcome=='Active'))
print('riluzole descriptors',r[cols].to_dict())
print('\nmatched inactive distance summary',inactive.distance_to_riluzole.describe().to_dict())
print('\nactive distance summary',active.distance_to_riluzole.describe().to_dict())
print('\nselected inactive descriptors')
print(inactive[cols].describe().loc[['mean','min','max']].to_string())
print('\nselected actives')
print(active[['cid']+cols+['distance_to_riluzole']].to_string(index=False))
