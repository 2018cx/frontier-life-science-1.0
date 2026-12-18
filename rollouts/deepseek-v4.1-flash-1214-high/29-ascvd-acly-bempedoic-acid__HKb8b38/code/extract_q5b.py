import gemmi
from rdkit import Chem
from rdkit.Geometry import Point3D
block=gemmi.cif.read_file('/app/analysis/7rig.cif').sole_block()
st=gemmi.read_structure('/app/analysis/7rig.cif')
res=None; cifname=None
for chain in st[0]:
 for r in chain:
  if r.name=='Q5B' and chain.name=='A': res=r; cifname=r.name
print('residue',res.name,res.seqid,[a.name for a in res][:10])
at=block.get_mmcif_category('_chem_comp_atom.')
bt=block.get_mmcif_category('_chem_comp_bond.')
ids=[]; elems=[]; arom=[]
for i,c in enumerate(at['comp_id']):
 if c=='Q5B' and at['type_symbol'][i].upper()!='H':
  ids.append(at['atom_id'][i]); elems.append(at['type_symbol'][i]); arom.append(at['pdbx_aromatic_flag'][i]=='Y')
# Some PDB deposition atom names can differ from component IDs but for Q5B match.
site={a.name:a for a in res}
print('component heavy',len(ids),'site atoms',len(site),'missing',set(ids)-set(site),'extra',set(site)-set(ids))
rw=Chem.RWMol(); imap={}
for name,el in zip(ids,elems):
 idx=rw.AddAtom(Chem.Atom(el)); imap[name]=idx
 if arom[idx]: rw.GetAtomWithIdx(idx).SetIsAromatic(True)
order={'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE,'trip':Chem.BondType.TRIPLE,'arom':Chem.BondType.AROMATIC,'delo':Chem.BondType.AROMATIC}
for i,c in enumerate(bt['comp_id']):
 if c=='Q5B':
  a,b=bt['atom_id_1'][i],bt['atom_id_2'][i]
  if a in imap and b in imap:
   rw.AddBond(imap[a],imap[b],order.get(bt['value_order'][i],Chem.BondType.SINGLE))
m=rw.GetMol()
conf=Chem.Conformer(m.GetNumAtoms()); conf.Set3D(True)
for name,i in imap.items():
 a=site[name]; p=a.pos
 conf.SetAtomPosition(i,Point3D(p.x,p.y,p.z))
m.AddConformer(conf)
try:
 Chem.SanitizeMol(m)
 print('sanitized',Chem.MolToSmiles(m))
except Exception as e:
 print('sanitize error',e); Chem.SanitizeMol(m,sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_PROPERTIES)
w=Chem.SDWriter('/app/analysis/q5b_bound.sdf');w.write(m);w.close()
print('wrote',m.GetNumAtoms(),m.GetNumBonds(),Chem.rdMolDescriptors.CalcMolFormula(m))
