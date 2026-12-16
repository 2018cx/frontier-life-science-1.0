import re
from rdkit import Chem
from rdkit.Geometry import Point3D

def _loops(text):
    lines=text.splitlines(); out=[]; i=0
    while i<len(lines):
        if lines[i].strip()=='loop_':
            i+=1; cols=[]
            while i<len(lines) and lines[i].strip().startswith('_'):
                cols.append(lines[i].strip()); i+=1
            rows=[]
            while i<len(lines):
                s=lines[i].strip()
                if not s or s.startswith('#') or s=='loop_' or s.startswith('_') or s.startswith('data_'):
                    break
                # all component loops used here have whitespace-delimited tokens without quoted strings
                rows.append(s.split()); i+=1
            out.append((cols,rows))
        else: i+=1
    return out

def component(cif_text):
    atoms=[]; bonds=[]
    for cols,rows in _loops(cif_text):
        if cols and cols[0]=='_chem_comp_atom.comp_id':
            ix={c:i for i,c in enumerate(cols)}
            for r in rows:
                atoms.append({'name':r[ix['_chem_comp_atom.atom_id']], 'element':r[ix['_chem_comp_atom.type_symbol']], 'charge':int(r[ix['_chem_comp_atom.charge']]), 'aromatic':r[ix['_chem_comp_atom.pdbx_aromatic_flag']]=='Y'})
        if cols and cols[0]=='_chem_comp_bond.comp_id':
            ix={c:i for i,c in enumerate(cols)}
            for r in rows:
                bonds.append((r[ix['_chem_comp_bond.atom_id_1']],r[ix['_chem_comp_bond.atom_id_2']],r[ix['_chem_comp_bond.value_order']]))
    return atoms,bonds

def mol_from_component(cif_text, coords=None, heavy_only=True):
    atoms,bonds=component(cif_text)
    rw=Chem.RWMol(); idx={}
    conf=Chem.Conformer()
    for a in atoms:
        if heavy_only and a['element']=='H': continue
        atom=Chem.Atom(a['element']); atom.SetFormalCharge(a['charge']); atom.SetProp('name',a['name'])
        if a['aromatic']: atom.SetIsAromatic(True)
        i=rw.AddAtom(atom); idx[a['name']]=i
        if coords is not None and a['name'] in coords:
            conf.SetAtomPosition(i,Point3D(*map(float,coords[a['name']])))
    order={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
    for a,b,o in bonds:
        if a in idx and b in idx:
            rw.AddBond(idx[a],idx[b],order[o])
    m=rw.GetMol()
    if coords is not None: m.AddConformer(conf,assignId=True)
    Chem.SanitizeMol(m)
    return m
