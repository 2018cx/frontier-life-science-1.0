"""Small shared coordinate helpers; use author numbering after checking reference sequences."""
from pathlib import Path
import gemmi, numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
base=Path(__file__).resolve().parent
raw=base/'raw';out=base/'out'
pairs={'7w80':('B','72Q'),'5tbm':('A','79A'),'5ufp':('A','86D'),'3f1p':('A',None),'9of0':('A',None)}
def cif(p):return gemmi.cif.read(str(raw/(p+'.cif'))).sole_block()
def text(x): return gemmi.cif.as_string(x) if x else ''
def struct(p):
    s=gemmi.read_structure(str(raw/(p+'.cif')));s.remove_hydrogens()
    # Highest individual occupancy; break ties by alphabetic alt ID
    for ch in s[0]:
        for r in ch:
            if not any(a.has_altloc() for a in r):continue
            for name in set(a.name for a in r):
                alts=sorted(((-a.occ,a.altloc) for a in r if a.name==name))
                for _,a in alts[1:]:r.remove_atom(name,a)
            for a in r:a.altloc='\x00'
    return s

def domain(p):
    s=struct(p); return {r.seqid.num:r.clone() for r in s[0][pairs[p][0]] if r.het_flag=='A' and 239<=r.seqid.num<=350}
def pos(a):return np.array(a.pos.tolist())
def xyz(atoms):return np.array([pos(a) for a in atoms])
def aa(r):return gemmi.find_tabulated_residue(r.name).one_letter_code
def ligand(p):
    ch,co=pairs[p];return next(r.clone() for r in struct(p)[0][ch] if r.name==co)
def ccd_mol(code,crystal=None):
    # Bond orders from CCD. Chirality computed from supplied coordinates, not CCD stereo fields.
    b=cif(code);mol=Chem.RWMol();index={};points=[]
    for row in b.find('_chem_comp_atom.',['atom_id','type_symbol','charge']+['pdbx_model_Cartn_'+i+'_ideal' for i in 'xyz']):
        name,el,charge,*pt=list(row)
        if el=='H':continue
        a=Chem.Atom(el);a.SetFormalCharge(int(charge));a.SetProp('name',name);index[name]=mol.AddAtom(a)
        if crystal is not None:
            obs=crystal[name][0];assert obs.element.name==el;points.append(pos(obs))
        else:points.append(np.array(pt,float))
    for a,b,o in b.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order']):
        if a in index and b in index:mol.AddBond(index[a],index[b],getattr(Chem.BondType,{'SING':'SINGLE','DOUB':'DOUBLE','TRIP':'TRIPLE'}[o]))
    mol=mol.GetMol();Chem.SanitizeMol(mol); conf=Chem.Conformer(len(index))
    for i,pt in enumerate(points):conf.SetAtomPosition(i,pt)
    mol.AddConformer(conf);Chem.AssignStereochemistryFrom3D(mol,replaceExistingTags=True)
    if crystal is not None:assert len(crystal)==len(index)
    return mol

def fit(source,target,subset=None):
    a,b=domain(source),domain(target);sel=sorted(a.keys()&b.keys())
    if subset is not None:sel=[i for i in sel if i in subset]
    x,y=[xyz([d[i]['CA'][0] for i in sel]) for d in (a,b)]
    x0,y0=x.mean(axis=0),y.mean(axis=0);u,_,vh=np.linalg.svd((x-x0).T@(y-y0));R=u@np.diag([1,1,np.linalg.det(u@vh)])@vh
    apply=lambda z:(z-x0)@R+y0
    return len(sel),np.sqrt(np.mean(np.sum((apply(x)-y)**2,axis=1))),apply
