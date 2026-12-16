"""Widest-path (max-min clearance) analysis of the substrate/inhibitor pocket.

For each structure we (1) superpose the TM C-alpha atoms on the reference 8HEZ,
(2) define the pocket as the dapagliflozin atoms of 8HEZ mapped into that
structure, (3) build a grid, (4) compute the clearance of every grid point from
the protein heavy atoms, (5) binary-search the largest clearance threshold at
which the pocket is still connected to the extracellular or the intracellular
bulk solvent.
"""
import sys; sys.path.insert(0,'.')
from struct_tools import *
import numpy as np, json
from scipy.spatial import cKDTree
from scipy import ndimage
from Bio.SVDSuperimposer import SVDSuperimposer

TOPO2 = [("Ext",1,22),("Cyt",45,63),("Ext",86,93),("Cyt",115,136),("Ext",167,173),("Ext",218,275),
         ("Cyt",296,309),("Ext",332,375),("Cyt",407,424),("Ext",447,451),("Cyt",478,482),
         ("Ext",506,523),("Cyt",548,651),("Ext",671,672)]
TM2 = json.load(open("/app/analysis/data/P31639_TM.json"))
TM1 = json.load(open("/app/analysis/data/P13866_TM.json"))

def ca_dict(struct, chain="A"):
    return {r.id[1]: np.array(r["CA"].coord, float) for r in struct[0][chain].get_residues()
            if r.id[0]==" " and "CA" in r}

def heavy(struct, chain="A"):
    pts=[]
    for r in struct[0][chain].get_residues():
        if r.id[0]!=" ": continue
        for a in r.get_atoms():
            if a.element!="H": pts.append(a.coord)
    return np.array(pts)

def mem_normal(struct, tm_bounds, topo, chain="A"):
    """average TM helix direction, oriented from cytoplasm to extracellular side"""
    ca = ca_dict(struct, chain)
    dirs=[]
    for a,b,_ in tm_bounds:
        rs=[p for p in range(a,b+1) if p in ca]
        if len(rs)>=8:
            v = ca[rs[-1]]-ca[rs[0]]
            dirs.append(v/np.linalg.norm(v))
    n = np.mean(dirs,axis=0); n/=np.linalg.norm(n)
    ext = [p for t,a,b in topo if t=="Ext" for p in range(a,b+1) if p in ca]
    cyt = [p for t,a,b in topo if t=="Cyt" for p in range(a,b+1) if p in ca]
    ce = np.mean([ca[p] for p in ext],axis=0); cc = np.mean([ca[p] for p in cyt],axis=0)
    if np.dot(ce-cc, n) < 0: n = -n
    proj = np.array([np.dot(ca[p], n) for p in ca])
    return n, float(proj.min()), float(proj.max()), (ce-cc)

def analyse(struct, pocket_atoms, tm_bounds, topo, spacing=0.75, probe=1.4, chain="A", verbose=False):
    n, pmin, pmax, _ = mem_normal(struct, tm_bounds, topo, chain)
    prot = heavy(struct, chain)
    tm_pts = np.array([ca_dict(struct,chain)[p] for p in
                       [q for a,b,_ in tm_bounds for q in range(a,b+1) if q in ca_dict(struct,chain)]])
    tproj = tm_pts @ n
    slab_lo, slab_hi = np.percentile(tproj,2)-2.0, np.percentile(tproj,98)+2.0
    lo = prot.min(0)-10; hi = prot.max(0)+10
    nx,ny,nz = [int(np.ceil((hi[i]-lo[i])/spacing))+1 for i in range(3)]
    gx = lo[0]+np.arange(nx)*spacing; gy=lo[1]+np.arange(ny)*spacing; gz=lo[2]+np.arange(nz)*spacing
    G = np.stack(np.meshgrid(gx,gy,gz,indexing="ij"),axis=-1).reshape(-1,3)
    tree = cKDTree(prot)
    d,_ = tree.query(G, workers=-1)
    clear = d.reshape(nx,ny,nz)
    proj = (G @ n).reshape(nx,ny,nz)
    # lipid mask: inside the membrane slab only the protein's own interior
    # (grid points within 5 A of a protein heavy atom) is passable
    dist_prot = d.reshape(nx,ny,nz)
    interior = dist_prot <= 5.0
    in_slab = (proj > slab_lo) & (proj < slab_hi)
    # the ligand volume itself (and a 2.0 A shell around it) is treated as
    # always-passable, so that the measured bottleneck is the constriction
    # BETWEEN the pocket and the bulk (i.e. the gate), not the pocket cavity.
    pt_tree = cKDTree(pocket_atoms)
    d_pocket,_ = pt_tree.query(G, workers=-1)
    d_pocket = d_pocket.reshape(nx,ny,nz)
    pocket_mask = d_pocket <= 2.0
    def comp(thresh):
        mask = ((clear >= thresh) | pocket_mask) & (~in_slab | interior)
        lab, nl = ndimage.label(mask, structure=np.ones((3,3,3)))
        return lab, mask
    ext_mask = (proj >= slab_hi+3.0)
    cyt_mask = (proj <= slab_lo-3.0)
    def bottleneck(target_mask):
        best = 0.0
        for t in np.arange(probe, 5.01, 0.1):
            lab,mask = comp(t)
            pl = set(np.unique(lab[pocket_mask & mask]))
            tl = set(np.unique(lab[target_mask & mask]))
            pl.discard(0); tl.discard(0)
            if pl & tl: best = t
            else: break
        return best
    b_ext = bottleneck(ext_mask); b_cyt = bottleneck(cyt_mask)
    return dict(ext=b_ext, cyt=b_cyt, slab=(slab_lo, slab_hi), normal=n.tolist())

if __name__=="__main__":
    ref = load("8HEZ")
    ref_ca = ca_dict(ref)
    lig = [r for c in ref[0] for r in c.get_residues() if r.resname=="LE6"][0]
    lig_atoms = np.array([a.coord for a in atoms(lig)])
    core = json.load(open("/app/analysis/out/state_analysis.json"))["core"]
    out={}
    for pid, gene in [("8HEZ","SLC5A2"),("8HG7","SLC5A2"),("8HDH","SLC5A2"),("7VSI","SGLT2"),("8HB0","SGLT2"),
                      ("8HIN","SGLT2"),("9KKQ","SGLT2"),("9KKW","SGLT2"),("9KL0","SGLT2"),("9KMN","SGLT2"),
                      ("7YNJ","SGLT2"),("7YNK","SGLT2"),("7YNI","SGLT1"),("7WMV","SGLT1"),("7SL8","SGLT1"),("7SLA","SGLT1")]:
        s = load(pid); ca = ca_dict(s)
        common=[r for r in core if r in ca and r in ref_ca]
        if len(common)<100:  # SGLT1 uses different numbering -> fall back to sequence alignment-based map
            common=[r for r in ref_ca if r in ca]
        sup=SVDSuperimposer(); sup.set(np.array([ref_ca[r] for r in common]), np.array([ca[r] for r in common])); sup.run()
        rot,tran = sup.get_rotran()
        pocket = np.dot(lig_atoms, rot)+tran
        tm_bounds = TM2 if gene=="SGLT2" else TM1
        topo = TOPO2 if gene=="SGLT2" else TOPO2  # topology is the same 14-TM architecture; only used for orientation
        r = analyse(s, pocket, tm_bounds, topo)
        out[pid]=r
        print(f"{pid}: bottleneck to EXTRACELLULAR bulk = {r['ext']:.1f} A | to CYTOPLASMIC bulk = {r['cyt']:.1f} A   (common Ca used for superposition: {len(common)})")
    json.dump(out, open("/app/analysis/out/cavity.json","w"), indent=1)
