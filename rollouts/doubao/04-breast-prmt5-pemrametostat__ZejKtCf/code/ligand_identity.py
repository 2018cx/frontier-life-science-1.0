from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import re
txt=open('/app/data/pdb/A1BLM.cif').read().splitlines()
# parse atoms (model coords) and bonds
atoms={}; order=[]
inloop=False; hdr=[]
i=0
while i<len(txt):
    if txt[i]=='loop_' and any('_chem_comp_atom.' in x for x in txt[i+1:i+6]):
        j=i+1; h=[]
        while txt[j].startswith('_chem_comp_atom.'): h.append(txt[j].strip()); j+=1
        idx_id=h.index('_chem_comp_atom.atom_id'); idx_el=h.index('_chem_comp_atom.type_symbol')
        idx_x=h.index('_chem_comp_atom.model_Cartn_x'); idx_y=h.index('_chem_comp_atom.model_Cartn_y'); idx_z=h.index('_chem_comp_atom.model_Cartn_z')
        idx_ar=h.index('_chem_comp_atom.pdbx_aromatic_flag')
        while j<len(txt) and txt[j].strip() and not txt[j].startswith('#') and not txt[j].startswith('loop') and not txt[j].startswith('_'):
            f=txt[j].split()
            aid=f[idx_id]; atoms[aid]=(f[idx_el],float(f[idx_x]),float(f[idx_y]),float(f[idx_z]),f[idx_ar]); order.append(aid); j+=1
        i=j; continue
    i+=1
bonds=[]
i=0
while i<len(txt):
    if txt[i]=='loop_' and any('_chem_comp_bond.' in x for x in txt[i+1:i+6]):
        j=i+1; h=[]
        while txt[j].startswith('_chem_comp_bond.'): h.append(txt[j].strip()); j+=1
        a1=h.index('_chem_comp_bond.atom_id_1'); a2=h.index('_chem_comp_bond.atom_id_2'); bo=h.index('_chem_comp_bond.value_order')
        while j<len(txt) and txt[j].strip() and not txt[j].startswith('#') and not txt[j].startswith('loop') and not txt[j].startswith('_'):
            f=txt[j].split(); bonds.append((f[a1],f[a2],f[bo])); j+=1
        break
    i+=1
print('parsed atoms:',len(atoms),'bonds:',len(bonds))
rw=Chem.RWMol()
idx={}
for aid in order:
    el,_,_,_,ar=atoms[aid]
    a=Chem.Atom(el); a.SetNoImplicit(False); idx[aid]=rw.AddAtom(a)
bmap={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
for a1,a2,bo in bonds: rw.AddBond(idx[a1],idx[a2],bmap[bo])
m=rw.GetMol()
Chem.SanitizeMol(m)
mh=Chem.AddHs(m)
print('RDKit formula:', rdMolDescriptors.CalcMolFormula(m), '| CIF states: C24 H32 N6 O3')
print('RDKit exact MW: %.3f | CIF states 452.549'%Descriptors.MolWt(m))
print('heavy atoms:', m.GetNumHeavyAtoms(), 'stereo centers:', rdMolDescriptors.CalcNumAtomStereoCenters(m))
print('InChIKey:', Chem.MolToInchiKey(m))
print('SMILES:', Chem.MolToSmiles(m))
# view-sdf check
m2=Chem.MolFromMolFile('/app/data/pdb/A1BLM_view.sdf')
if m2: print('view.sdf formula:', rdMolDescriptors.CalcMolFormula(m2), 'InChIKey match:', Chem.MolToInchiKey(m2)==Chem.MolToInchiKey(m))
