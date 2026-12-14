import gzip, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from Bio.PDB import PDBParser, Selection
from Bio.PDB.SASA import ShrakeRupley
sys.path.insert(0,'/app/analysis/struct')
from imgt import imgt_number, region
three2one={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
POS={'LYS':1.0,'ARG':1.0}; NEG={'ASP':-1.0,'GLU':-1.0}
def seq_of(ch): return ''.join(three2one[r.get_resname()] for r in ch if r.id[0]==' ' and r.get_resname() in three2one)
def res_of(ch): return [r for r in ch if r.id[0]==' ' and r.get_resname() in three2one]
def load(pdb):
    return PDBParser(QUIET=True).get_structure('x', gzip.open(pdb,'rt'))[0]
def heavy_atoms(chains, model):
    ats=[]
    for ch in chains:
        for r in model[ch]:
            if r.id[0]!=' ' or r.get_resname() not in three2one: continue
            for a in r:
                if a.element!='H': ats.append(a)
    return ats
def atom_table(atoms):
    coords=np.array([a.coord for a in atoms])
    res=np.array([f'{a.get_parent().get_parent().id}{a.get_parent().id[1]}' for a in atoms])
    rn=np.array([a.get_parent().id[1] for a in atoms]); ch=np.array([a.get_parent().get_parent().id for a in atoms])
    aa=np.array([a.get_parent().get_resname() for a in atoms])
    q=np.zeros(len(atoms))
    for i,a in enumerate(atoms):
        if a.get_parent().get_resname() in POS and a.get_name() in ('NZ','NH1','NH2'): q[i]=1.0
        if a.get_parent().get_resname() in NEG and a.get_name() in ('OD1','OD2','OE1','OE2'): q[i]=-1.0
    return dict(coords=coords,res=res,rn=rn,ch=ch,aa=aa,q=q)
_CDR_CACHE={}
def cdr_residues(model, hch, lch):
    key=(id(model),hch,lch)
    if key in _CDR_CACHE: return _CDR_CACHE[key]
    out=set()
    for ch in (hch,lch):
        seq=''.join(three2one[r.get_resname()] for r in model[ch] if r.id[0]==' ' and r.get_resname() in three2one)
        mp,_,_,_=imgt_number(seq)
        for i,p in mp.items():
            if region(p).startswith('CDR'): out.add(f'{ch}{i}')
    _CDR_CACHE[key]=out
    return out
def surface_points(model, chains, grid=2.5):
    ats=heavy_atoms(chains, model)
    sr=ShrakeRupley(); sr.compute(model, level='A')
    pts=np.array([a.coord for a in ats if a.sasa>0.4])
    if len(pts)==0: pts=np.array([a.coord for a in ats])
    # voxel clustering
    keys=np.floor(pts/grid).astype(int)
    _,idx=np.unique(keys,axis=0,return_index=True)
    return pts[idx]
def fibo(n):
    pts=[]; ga=np.pi*(3-np.sqrt(5))
    for i in range(n):
        z=1-2*(i+0.5)/n; r=np.sqrt(1-z*z); th=ga*i
        pts.append([np.cos(th)*r,np.sin(th)*r,z])
    return np.array(pts)
def dock(receptor_model, rchains, fab_model, fchains, n_dirs=12, n_spins=8, n_tilts=5, verbose=False, return_raw=False):
    rec=atom_table(heavy_atoms(rchains, receptor_model))
    fab=atom_table(heavy_atoms(fchains, fab_model))
    hch,lch=fchains
    cdr=cdr_residues(fab_model,hch,lch)
    cdr_mask=np.array([r in cdr for r in fab['res']])
    par_center=fab['coords'][cdr_mask].mean(0)
    fab_center=fab['coords'].mean(0)
    forward=par_center-fab_center; forward/=np.linalg.norm(forward)
    anchors=surface_points(receptor_model, rchains)
    if len(anchors)>120:
        anchors=anchors[np.linspace(0,len(anchors)-1,120).astype(int)]
    rt=cKDTree(rec['coords'])
    spins=np.linspace(0,2*np.pi,n_spins,endpoint=False)
    tilts=np.linspace(0,0.7,n_tilts)
    azs=np.linspace(0,2*np.pi,n_dirs,endpoint=False)
    results=[]
    c0=fab['coords'].copy()
    for ap0 in anchors:
        d,ii=rt.query(ap0, k=min(10,len(rec['coords'])))
        local=rec['coords'][np.atleast_1d(ii)]
        normal0=ap0-local.mean(0); normal0/= (np.linalg.norm(normal0)+1e-9)
        for gap in (4.0,6.5,9.0):
          ap=ap0+normal0*gap
          inward=-normal0
          aux=np.array([1.,0.,0.]) if abs(inward[0])<0.9 else np.array([0.,1.,0.])
          u=np.cross(inward,aux); u/=np.linalg.norm(u); v=np.cross(inward,u)
          for tilt in tilts:
            for az in azs:
                target=inward*np.cos(tilt)+(u*np.cos(az)+v*np.sin(az))*np.sin(tilt)
                target/=np.linalg.norm(target)
                R1=Rotation.align_vectors([target],[forward])[0]
                for sp in spins:
                    R=(Rotation.from_rotvec(target*sp)*R1).as_matrix()
                    coords=(c0-par_center)@R.T+ap
                    dlist,_=rt.query(coords, k=1, workers=-1)
                    contacts=int(((dlist>=2.3)&(dlist<=5.0)).sum())
                    clashes=int((dlist<2.0).sum())
                    results.append((contacts-1.5*clashes,contacts,clashes,0.0,ap,R))
    results.sort(key=lambda x:-x[0])
    raw_snapshot=list(results)
    # second-stage screened electrostatics for top 300 candidates
    qidx=np.where(fab['q']!=0)[0]; rq=np.where(rec['q']!=0)[0]
    recq=cKDTree(rec['coords'][rq])
    rescored=[]
    for tup in results[:300]:
        score,contacts,clashes,ele,ap,R=tup
        coords=(c0-par_center)@R.T+ap
        ele=0.0
        if len(qidx):
            nbr=recq.query_ball_point(coords[qidx], 9.0)
            for qi,nb in zip(qidx,nbr):
                if not nb: continue
                glob=rq[np.array(nb)]
                v=rec['coords'][glob]-coords[qi]; r=np.linalg.norm(v,axis=1)
                ele+=np.sum(fab['q'][qi]*rec['q'][glob]*np.exp(-0.126*r)/(80.0*r))
        rescored.append((score+8.0*ele,contacts,clashes,ele,ap,R))
    results=rescored
    results.sort(key=lambda x:-x[0])
    # greedy cluster on Fab transformed CA coords, 5 A
    def fab_ca(R,ap):
        ca=np.array([a.coord for a in heavy_atoms(fchains,fab_model) if a.get_name()=='CA'])
        return (ca-par_center)@R.T+ap
    clusters=[]
    for res_ in results:
        score,contacts,clashes,ele,ap,R=res_
        ca=fab_ca(R,ap)
        if any(np.linalg.norm(ca-c['ca'],axis=1).mean()<5.0 for c in clusters): continue
        clusters.append(dict(score=score,contacts=contacts,clashes=clashes,ele=ele,ap=ap,R=R,ca=ca))
        if len(clusters)>=10: break
    if return_raw: return clusters, rec, fab, raw_snapshot, c0, par_center
    return clusters, rec, fab
