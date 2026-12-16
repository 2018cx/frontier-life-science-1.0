from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy
import subprocess as sp,numpy as np
lig=[l for l in open('4P6G.pdb') if l.startswith('HETATM') and l[17:22]=='2FZ A'];ref=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromMolFile('2FZ.sdf'),Chem.MolFromPDBBlock(''.join(lig),sanitize=False));ref=Chem.AddHs(ref,addCoords=True);s,ok,msg=PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(ref)[0]);assert ok,msg;open('xt.pdbqt','w').write(s)
for k in ['xt','2FZ_42','ril_42']:
 open('top.pdbqt','w').write(open(k+'.pdbqt').read().split('ENDMDL')[0].replace('MODEL 1',''))
 args=['./vina','--receptor','rec.pdbqt','--ligand','top.pdbqt','--cpu','1','--seed','42','--score_only']+sum(([f'--center_{a}',str(b),f'--size_{a}','24'] for a,b in zip('xyz',[29.5268,-19.73337,17.16231])),[])
 print(k,sp.check_output(args,text=True).split('Estimated Free Energy')[-1][:100])
