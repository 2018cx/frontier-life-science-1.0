from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from meeko import PDBQTMolecule,RDKitMolCreate
from scipy.spatial.distance import cdist
import numpy as np
for p,n in [('5L4Q','LKB'),('5TE0','XIN')]:
 ref=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromMolFile(n+'.sdf'),Chem.MolFromPDBFile(n+'ref.pdb'))
 prot=[l for l in open(p+'rec.pdb') if l.startswith('ATOM')];xyz=np.array([list(map(float,l[30:54].split())) for l in prot]);kept={l[22:26] for l in open(p+'.pdbqt') if l.startswith('ATOM')};miss=[i for i,l in enumerate(prot) if l[22:26] not in kept];print(p,'min omitted to ref',cdist(xyz[miss],ref.GetConformer().GetPositions()).min())
 for lig in [n,'drug']:
  for seed in [31,82]:
   f=p+lig+str(seed)+'.pdbqt';m=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(f,skip_typing=True))[0]);print(f,open(f).readlines()[1].strip())
   if lig==n:print('RMSDs',np.round([rdMolAlign.CalcRMS(m,ref,prbId=c.GetId()) for c in m.GetConformers()],3));continue
   dist=cdist(xyz,m.GetConformer().GetPositions());print('min omitted',dist[miss].min(),'min all',dist.min(),'polar',[(prot[i][12:26],round(float(dist[i,j]),2)) for i,j in zip(*np.where(dist<3.5)) if prot[i][76:78].strip() in ('O','N') and m.GetAtomWithIdx(int(j)).GetSymbol() in ('O','N')]);
   if seed==31:first=m
   else:print('seed RMSD',rdMolAlign.CalcRMS(m,first))
