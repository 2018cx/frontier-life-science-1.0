import numpy as np, gemmi
from scipy import stats
S='/app/data/struct/'
st=gemmi.read_pdb('/tmp/6f7b.pdb')
def load(path):
    m=gemmi.read_ccp4_map(path, setup=True)
    m.setup(0.0); return m
for tag,path in [('2mFo-DFc?','/app/data/maps/6f7b.ccp4'),('diff?','/app/data/maps/6f7b_diff.ccp4')]:
    mp=load(path); grid=mp.grid
    print(tag,'shape',grid.shape,'unit_cell',grid.unit_cell.parameters[:3])
    def sample(resname, atom_filter=None):
        vals=[]
        for model in st:
            for ch in model:
                for res in ch:
                    if res.name!=resname: continue
                    for a in res:
                        if atom_filter and a.name not in atom_filter: continue
                        vals.append(grid.interpolate_value(a.pos))
        return np.array(vals)
    cvq=sample('CVQ'); ca=np.array([grid.interpolate_value(a.pos) for model in st for ch in model for res in ch if res.het_flag=='A' for a in res if a.name=='CA'])
    # solvent: random points >5A from any protein atom
    prot=[a.pos for model in st for ch in model for res in ch if res.het_flag=='A' for a in res]
    rng=np.random.default_rng(5); sol=[]
    uc=grid.unit_cell
    while len(sol)<2000:
        p=gemmi.Position(*[rng.random()*d for d in (uc.a,uc.b,uc.c)])
        if all(p.dist(q)>5 for q in prot): sol.append(grid.interpolate_value(p))
    sol=np.array(sol)
    z=(cvq.mean()-sol.mean())/sol.std()
    print(f'  CVQ n={len(cvq)} mean={cvq.mean():.3f} median={np.median(cvq):.3f} frac>1sigma={np.mean(cvq>(sol.mean()+sol.std())):.2f}')
    print(f'  protein CA mean={ca.mean():.3f}; solvent mean={sol.mean():.3f} sd={sol.std():.3f}; CVQ z={z:.2f}; CA z={(ca.mean()-sol.mean())/sol.std():.2f}')
    # empirical blob control
    ctrl=[]
    while len(ctrl)<500:
        p=gemmi.Position(*[rng.random()*d for d in (uc.a,uc.b,uc.c)])
        if all(p.dist(q)>6 for q in prot):
            blob=np.mean([grid.interpolate_value(gemmi.Position(p.x+dx,p.y+dy,p.z+dz)) for dx in(-1,0,1) for dy in(-1,0,1) for dz in(-1,0,1)])
            ctrl.append((blob-sol.mean())/sol.std())
    obs=(cvq.mean()-sol.mean())/sol.std()
    ctrl=np.array(ctrl)
    print(f'  random-blob null: mean={ctrl.mean():.2f} sd={ctrl.std():.2f}; empirical p={(ctrl>=obs).mean():.4f}')
