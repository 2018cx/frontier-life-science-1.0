from Bio.PDB import PDBParser,ShrakeRupley
from Bio.PDB.PDBIO import PDBIO,Select
import numpy as np,pandas as pd
class Heavy(Select):
 def accept_atom(self,atom):return atom.element!='H' and atom.element!='D'
s=PDBParser().get_structure('r','/app/analysis/docking/receptor_fixed.pdb')
io=PDBIO();io.set_structure(s);io.save('/app/analysis/docking/receptor_heavy.pdb',Heavy())
s=PDBParser().get_structure('r','/app/analysis/docking/receptor_heavy.pdb')
ShrakeRupley().compute(s,level='R')
center=np.load('/app/analysis/docking/active_center.npy')
rows=[]
for r in s[0]['B']:
 if 'CA' not in r:continue
 xyz=r['CA'].coord
 rows.append({'residue':r.id[1],'resname':r.get_resname(),'sasa':r.sasa,'distance_active':np.linalg.norm(xyz-center),'xyz':xyz})
df=pd.DataFrame(rows);eligible=df[df.distance_active>20].sort_values('sasa',ascending=False)
print('TOP EXPOSED\n',eligible.head(15).drop(columns='xyz').to_string(index=False))
seed=eligible.iloc[0]
near=eligible[(eligible.distance_active>20)&(eligible.xyz.apply(lambda x:np.linalg.norm(x-seed.xyz)<=8))]
patch=df[df.residue.isin(near.residue)]
control=np.vstack(patch.xyz).mean(0)
print('CONTROL SEED',seed.residue,seed.resname,'patch residues',patch.residue.tolist(),'center',control,'distance from active',np.linalg.norm(control-center))
np.save('/app/analysis/docking/surface_center.npy',control);patch.drop(columns='xyz').to_csv('/app/analysis/docking/surface_control_residues.csv',index=False)
