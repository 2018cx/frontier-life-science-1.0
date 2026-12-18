import numpy as np,pandas as pd,requests,json
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors,rdFMCS
S=Path('/app/analysis/data/structures')
# Confirm chemical identity from PubChem SDF versus the PDB VIA ligand.
pub=Chem.SDMolSupplier(str(S/'sildenafil.sdf'),removeHs=True)[0]
pub_s=Chem.MolToSmiles(pub,canonical=True,isomericSmiles=True)
# Build a minimal PDB block for VIA and its CONECT records from 1UDT.
lines=[]
for l in open(S/'1UDT.pdb'):
    if l.startswith(('HETATM','CONECT')) and (l.startswith('CONECT') or l[17:20].strip()=='VIA'): lines.append(l)
lig=Chem.MolFromPDBBlock(''.join(lines),sanitize=True,removeHs=True,proximityBonding=False)
lig_s=Chem.MolToSmiles(lig,canonical=True,isomericSmiles=True)
print('PubChem',pub_s)
mcs=rdFMCS.FindMCS([pub,lig],atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareAny,ringMatchesRingOnly=True); print('PubChem formula',rdMolDescriptors.CalcMolFormula(pub),'same heavy-atom graph',mcs.numAtoms==pub.GetNumHeavyAtoms()==lig.GetNumHeavyAtoms(),'MCS atoms',mcs.numAtoms)
# Protein contacts in the co-crystal.
p=PDBParser(QUIET=True); st=p.get_structure('pde',str(S/'1UDT.pdb'))[0]; chain=st['A']; ligres=[r for r in chain if r.resname=='VIA'][0]
la=np.array([a.coord for a in ligres if a.element!='H']); contacts=[]
for res in chain:
 if res.id[0]!=' ': continue
 ra=np.array([a.coord for a in res if a.element!='H'])
 if len(ra) and np.min(np.linalg.norm(ra[:,None,:]-la[None,:,:],axis=2))<=4.0:
  contacts.append(f'{res.resname}{res.id[1]}')
print('1UDT protein residues within 4A of VIA',len(contacts),','.join(contacts))
# AlphaFold full-length MAPT disorder/confidence annotation.
conf=[]
with open(S/'AF-P10636-F1.pdb') as f:
 for l in f:
  if l.startswith('ATOM') and l[12:16].strip()=='CA': conf.append(float(l[60:66]))
conf=np.array(conf)
print('AlphaFold MAPT residues',len(conf),'mean pLDDT',conf.mean(),'fraction<50',np.mean(conf<50),'fraction>=70',np.mean(conf>=70))
# PHF fibril core geometry/heterogens.
p2=PDBParser(QUIET=True); phf=p2.get_structure('phf',str(S/'5O3L.pdb'))[0]
residues=set(); het=set()
for c in phf:
 for r in c:
  if r.id[0]==' ': residues.add((r.resname,r.id[1]))
  elif r.id[0] not in ['W']: het.add(r.resname)
print('5O3L ordered tau residues per representative chain range',min(x[1] for x in residues),max(x[1] for x in residues),'chains',len(list(phf)),'non-water heterogens',sorted(het))
