from rdkit import Chem
from rdkit.Chem import rdFreeSASA
import warnings; warnings.filterwarnings('ignore')

path='/app/data/pdb/9MGL_fromcif.pdb'
mol=Chem.MolFromPDBFile(path, removeHs=False, sanitize=False, proximityBonding=False)
rdFreeSASA.CalcSASA(mol, rdFreeSASA.classifyAtoms(mol))

def ids_for(resname):
    return [a.GetIdx() for a in mol.GetAtoms() if (lambda i: i is not None and i.GetResidueName().strip()==resname and i.GetChainId()=='A')(a.GetPDBResidueInfo())]
lig_ids=ids_for('A1BLM'); mta_ids=ids_for('MTA')

def isolated_sasa(ids):
    rw=Chem.RWMol(mol)
    for i in sorted(set(range(mol.GetNumAtoms()))-set(ids), reverse=True): rw.RemoveAtom(i)
    m=rw.GetMol()
    rdFreeSASA.CalcSASA(m, rdFreeSASA.classifyAtoms(m))
    return sum(a.GetDoubleProp('SASA') for a in m.GetAtoms())
sasa_complex=sum(mol.GetAtomWithIdx(i).GetDoubleProp('SASA') for i in lig_ids)
sasa_mta=sum(mol.GetAtomWithIdx(i).GetDoubleProp('SASA') for i in mta_ids)
free_lig=isolated_sasa(lig_ids); free_mta=isolated_sasa(mta_ids)
print('A1BLM: SASA free %.1f, complex %.1f, buried %.1f%%'%(free_lig, sasa_complex, 100*(1-sasa_complex/free_lig)))
print('MTA  : SASA free %.1f, complex %.1f, buried %.1f%%'%(free_mta, sasa_mta, 100*(1-sasa_mta/free_mta)))
