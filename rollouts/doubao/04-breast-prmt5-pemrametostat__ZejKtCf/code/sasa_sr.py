from Bio.PDB import MMCIFParser
import numpy as np, warnings
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
st=next(MMCIFParser(QUIET=True).get_structure('x','/app/data/pdb/9MGL.cif').get_models()); A=st['A']
RAD={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'H':1.2}; PROBE=1.4
# Fibonacci sphere, 100 points
npt=100
idx=np.arange(npt); z=1-2*(idx+0.5)/npt; r=np.sqrt(1-z*z); th=np.pi*(1+5**0.5)*idx
sphere=np.c_[r*np.cos(th), r*np.sin(th), z]

def sasa(atoms, tree_atoms=None, tree=None):
    coords=np.array([a.coord for a in atoms]); rad=np.array([RAD.get(a.element,1.7) for a in atoms])
    if tree is None:
        tree=cKDTree(coords); ta=coords; tr=rad
    else: ta,tr=tree_atoms,tree
    out=np.zeros(len(atoms))
    for i,(c,rv) in enumerate(zip(coords,rad)):
        R=rv+PROBE
        pts=c+R*sphere
        neigh=tree.query_ball_point(c, R+tr.max()+PROBE)
        neigh=[j for j in neigh if j!=i or tree_atoms is not None]
        blocked=np.zeros(npt,bool)
        for j in neigh:
            d=pts-ta[j]
            inside=(d*d).sum(1) < (tr[j]+PROBE)**2 - 1e-9
            blocked|=inside
        frac=1-blocked.mean()
        out[i]=4*np.pi*R*R*frac
    return out

def heavy(res): return [a for a in res.get_atoms() if a.element and a.element!='H']
prot=[a for r in A.get_residues() if r.id[0]==' ' for a in heavy(r)]
lig=heavy(next(r for r in A.get_residues() if r.get_resname()=='A1BLM'))
mta=heavy(next(r for r in A.get_residues() if r.get_resname()=='MTA'))
complex_atoms=prot+lig+mta
cc=np.array([a.coord for a in complex_atoms]); cr=np.array([RAD.get(a.element,1.7) for a in complex_atoms])
tree=cKDTree(cc)
for name, atoms in [('A1BLM',lig),('MTA',mta)]:
    # map ligand atoms into complex tree indices
    pos={id(a):k for k,a in enumerate(complex_atoms)}
    idxs=[pos[id(a)] for a in atoms]
    # SASA in complex: evaluate those atoms against whole tree
    sub=[complex_atoms[k] for k in idxs]
    in_complex=sasa(sub, cc, cr, ) if False else None
    # custom: call sasa with tree and self-inclusion handling
    def sasa_sub():
        out=[]
        for k in idxs:
            c=cc[k]; R=cr[k]+PROBE; pts=c+R*sphere
            neigh=tree.query_ball_point(c, R+cr.max()+PROBE)
            blocked=np.zeros(npt,bool)
            for j in neigh:
                if j==k: continue
                blocked |= ((pts-cc[j])**2).sum(1) < (cr[j]+PROBE)**2 -1e-9
            out.append(4*np.pi*R*R*(1-blocked.mean()))
        return np.array(out)
    sc=sasa_sub().sum()
    sf=sasa(atoms).sum()
    print(f'{name}: SASA free {sf:.1f} A^2, in complex {sc:.1f} A^2, buried {100*(1-sc/sf):.1f}%')
