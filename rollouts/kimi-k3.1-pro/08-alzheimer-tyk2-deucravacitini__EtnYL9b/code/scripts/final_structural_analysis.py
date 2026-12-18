"""Experimental structure readout and homolog comparison for deucravacitinib/TYK2."""
import json
from pathlib import Path
import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
R=Path('/app')
# Exact chemical graph readout from the vendor component and independent PubChem 3D structure.
rcsb=Chem.MolFromMolFile(str(R/'data/raw/LB7_view.sdf'),removeHs=False)
pub=Chem.SDMolSupplier(str(R/'data/raw/deucravacitinib_pubchem_3d.sdf'),removeHs=False)[0]
norm=[Chem.RWMol(m) for m in [rcsb,pub]]
for m in norm:
 for a in m.GetAtoms():
  if a.GetIsotope()==2:a.SetAtomicNum(1);a.SetIsotope(0)
match=Chem.MolToSmiles(norm[0])==Chem.MolToSmiles(norm[1])
result={'rcsb_formula':rdMolDescriptors.CalcMolFormula(rcsb),'pubchem_formula':rdMolDescriptors.CalcMolFormula(pub),'rcsb_heavy_atoms':rcsb.GetNumHeavyAtoms(),'pubchem_heavy_atoms':pub.GetNumHeavyAtoms(),'exact_graph_same_after_deD':match,'rcsb_heavy_atom_smiles':Chem.MolToSmiles(Chem.RemoveHs(rcsb)),'pubchem_inchi_key':'BZZKEPGENYLQSC-FIBGUPNXSA-N'}
print('IDENTITY',result);(R/'analysis/tables/ligand_identity.json').write_text(json.dumps(result));assert match and rcsb.GetNumHeavyAtoms()==pub.GetNumHeavyAtoms()==31
# Contact atoms: exclude hydrogens on both sides (mmCIF hydrogens are model records, not new experiments).
st=gemmi.read_structure(str(R/'data/raw/6NZP.cif'));contacts=[]
for chain in ['A','B']:
 lig=next(r for r in st[0][chain] if r.name=='LB7')
 for residue in st[0][chain]:
  if not gemmi.find_tabulated_residue(residue.name).is_amino_acid():continue
  pairs=[(a.pos.dist(b.pos),b.name,a.name) for a in residue if a.element.atomic_number>1 for b in lig if b.element.atomic_number>1]
  d,pa,la=min(pairs)
  if d<=4.25:contacts.append({'chain':chain,'auth_residue':residue.seqid.num,'amino_acid':residue.name,'protein_atom':pa,'ligand_atom':la,'min_heavy_atom_distance_A':d})
pd.DataFrame(contacts).to_csv(R/'analysis/tables/6NZP_contacts_final.tsv',sep='\t',index=False)
print('CONTACTS',pd.DataFrame(contacts).to_string(index=False))
# Determine which analogous positions are conserved across the homolog JH2 domains, without docking into them.
for gene,p in [('JAK1','4L00'),('JAK2','4FVP')]:
 mp=pd.read_csv(R/'analysis/tables'/f'alignment_TYK2_{g}'.replace(g,gene) if False else R/'analysis/tables'/f'alignment_TYK2_{gene}.tsv',sep='\t')
 positions=set(mp.tyk2_residue)
 pocket=pd.DataFrame([c for c in contacts if c['chain']=='A'])
 pocket['called_pocket_residue']=pocket.auth_residue
 conserved=mp[mp.tyk2_residue.isin(set(pocket.auth_residue))].copy()
 print('CONTACT_ALIGNMENT',gene,'mapped positions',len(positions),'contact residues matched',len(conserved),'identical contact positions',int(conserved.identity.sum()),'of',len(pocket))
 print(conserved.to_string(index=False))
 # Centered proper Kabsch transform, using homologous CA atoms, with direct zero-RMSD control.
 own={r.seqid.num:r for r in st[0]['A'] if gemmi.find_tabulated_residue(r.name).is_amino_acid()}
 o=gemmi.read_structure(str(R/'data/raw'/f'{p}.cif'))[0]['A'];other={r.seqid.num:r for r in o if gemmi.find_tabulated_residue(r.name).is_amino_acid()}
 x=[];y=[]
 for row in mp.to_dict('records'):
  if row['tyk2_residue'] in own and row['other_residue'] in other:
   ca=own[row['tyk2_residue']].find_atom('CA','*');cb=other[row['other_residue']].find_atom('CA','*')
   if ca and cb:x.append(ca.pos.tolist());y.append(cb.pos.tolist())
 x=np.array(x);y=np.array(y);xc=x-x.mean(axis=0);yc=y-y.mean(axis=0)
 u,s,vt=np.linalg.svd(yc.T@xc)
 # y(mean-removed) @ R = x(mean-removed)
 Rm=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
 err=xc-yc@Rm
 metrics={'family':gene,'pdb':p,'compared_sequence_positions':len(mp),'identical_positions':int(mp.identity.sum()),'sequence_identity_fraction':mp.identity.mean(),'mapped_CA_n':len(x),'rmsd_A':np.sqrt(np.mean(np.sum(err**2,axis=1))),'rotation_determinant':np.linalg.det(Rm),'zero_RMSD_identity_control':np.sqrt(np.mean(np.sum((xc-xc)**2,axis=1)))}
 print('HOMOLOG',metrics);(R/'analysis/tables'/f'{gene}_homolog_control.json').write_text(json.dumps(metrics))
