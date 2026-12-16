import numpy as np,glob
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from meeko import PDBQTMolecule,RDKitMolCreate
p=open('4P6G.pdb').readlines();lig=[l for l in p if l.startswith('HETATM') and l[17:22]=='2FZ A'];rec=open('rec.pdb').readlines()
def xyz(lines):return np.array([l[30:54].split() for l in lines],float)
x=xyz(lig);r=xyz(rec);res=np.array([int(l[22:26]) for l in rec]);names=np.array([l[12:16].strip() for l in rec]);print('omitted distances',[(k,cdist(r[res==k],x).min()) for k in [98,104,218]])
def stats(y):
 d=cdist(r,y).min(1);return [round(float(d[(res==k)&(names==a)].min()),2) for k,a in [(25,'SG'),(164,'ND1'),(164,'NE2')]],sorted(set(l[17:20]+l[22:26].strip() for l,v in zip(rec,d) if v<4)),sum(cdist(y,x).min(1)<2)
print('crystal',stats(x));print('site',[(l[12:26],l[30:54]) for l in rec if int(l[22:26]) in [25,164,184] and l[12:16].strip()=='CA'])
for f in sorted(glob.glob('ril_*.pdbqt')+glob.glob('n?_*.pdbqt')+glob.glob('2FZ_*.pdbqt')):
 poses=open(f).read().split('ENDMDL')[:-1];
 if not poses:continue
 y=xyz([l for l in poses[0].splitlines() if l.startswith('ATOM') and l.split()[-1]!='HD']);print(f,poses[0].split('RESULT:')[1].split()[0],stats(y))
 if f.startswith('2FZ'):
  ref=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromMolFile('2FZ.sdf'),Chem.MolFromPDBBlock(''.join(lig),sanitize=False));m=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(f,skip_typing=True))[0]);print('heavy',ref.GetNumAtoms(),m.GetNumAtoms(),'symmetry corrected in frame RMSD',[round(rdMolAlign.CalcRMS(m,ref,prbId=j),3) for j in range(m.GetNumConformers())])
