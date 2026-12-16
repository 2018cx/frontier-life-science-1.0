from pathlib import Path
import numpy as np,pandas as pd,gemmi
from rdkit import Chem
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from meeko import PDBQTMolecule,RDKitMolCreate
from rdkit.Chem import rdMolAlign, rdFMCS
D=Path('data/raw'); W=Path('analysis/struct'); O=Path('analysis/tables')

def ref_ligands():
 d=MMCIF2Dict(str(D/'IQM.cif')); m=Chem.SDMolSupplier(str(D/'IQM_ideal.sdf'),removeHs=False)[0]; ip=np.array([[float(x) for x in d['_chem_comp_atom.pdbx_model_Cartn_'+k+'_ideal']] for k in ['x','y','z']]).T
 assert np.max(abs(m.GetConformer().GetPositions()-ip))<0.001
 m=Chem.RemoveHs(m); names=[n for n,e in zip(d['_chem_comp_atom.atom_id'],d['_chem_comp_atom.type_symbol']) if e!='H']; s=gemmi.read_structure(str(D/'8TNB.cif')); res={}
 for ch in s[0]:
  for lig in ch:
   if lig.name=='IQM':
    a=Chem.Mol(m); coords={x.name:x.pos.tolist() for x in lig}
    for i,k in enumerate(names):a.GetConformer().SetAtomPosition(i,coords[k]);
    res[ch.name]=a
 return res

def heavy_rms(a,r):
 a=Chem.Mol(a); assert a.GetNumAtoms()==r.GetNumAtoms();
 # Match all heavy atoms with atom elements and bond orders, ignoring amine charge.
 q=Chem.MolFromSmarts(rdFMCS.FindMCS([a,r],bondCompare=rdFMCS.BondCompare.CompareOrderExact).smartsString)
 assert q.GetNumAtoms()==r.GetNumAtoms(), (Chem.MolToSmiles(a),Chem.MolToSmiles(r),q.GetNumAtoms())
 return min(rdMolAlign.AlignMol(Chem.Mol(a),r,atomMap=list(zip(i,j))) for i in a.GetSubstructMatches(q,uniquify=False) for j in r.GetSubstructMatches(q,uniquify=False))
refs=ref_ligands(); rows=[]
for p in sorted(W.glob('?_*cvl*.pdbqt')):
 if not p.stat().st_size:continue
 ch,k,s,seed=p.stem.split('_'); m=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(p),skip_typing=True))[0]); rows.append([ch,s,seed,*[heavy_rms(m,r) for r in refs.values()]])
tab=pd.DataFrame(rows,columns=['PARP1_chain','CVL218_form','seed',*['RMSD_to_IQM_'+c for c in refs]]); print(tab.round(3).to_string(index=False)); tab.to_csv(O/'dock_conformer_vs_IQM.tsv',sep='\t',index=False)
print('IQM crystal pairwise conformer distances',[(i,j,round(heavy_rms(refs[i],refs[j]),3)) for i in refs for j in refs if i<j])
