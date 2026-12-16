"""(a) DFG geometry in reference kinase structures (1ATP: PKA with ATP; 2GQG: ABL with PD173955),
(b) ligand solvent-accessible surface burial (Shrake-Rupley), (c) imatinib heavy-atom RMSD across
independent PDB entries after superposing kinase-domain CA atoms."""
import warnings, math, json, itertools
warnings.filterwarnings('ignore')
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB import MMCIFParser

resn3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
p = MMCIFParser(QUIET=True)

def dih(p0,p1,p2,p3):
    b0=p0-p1;b1=p2-p1;b2=p3-p2;b1n=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1n)*b1n;w=b2-np.dot(b2,b1n)*b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n,v),w),np.dot(v,w)))

def dfg_geom(entry, chain, asp_num):
    s=p.get_structure(entry, f'/app/data/raw/pdb/{entry}.cif')[0][chain]
    rm={r.id[1]:r for r in s if r.id[0]==' '}
    seq={i:resn3.get(r.get_resname(),'X') for i,r in rm.items()}
    # locate DFG nearest the supplied asp number
    cand=[i for i in seq if seq[i]=='D' and seq.get(i+1)=='F' and seq.get(i+2)=='G']
    d=min(cand,key=lambda i:abs(i-asp_num))
    D=rm[d];F=rm[d+1]
    candH=[i for i in seq if seq[i]=='H' and d-30<i<d-10]
    h=min(candH,key=lambda i:abs(i-(d-20))); H=rm[h]
    cen=lambda r,a: np.mean([x.get_coord() for x in r if x.get_id() in a],axis=0)
    return dict(entry=entry, chain=chain, dfg_asp=d, his=h,
        chi1_dfg_asp=round(dih(D['N'].get_coord(),D['CA'].get_coord(),D['CB'].get_coord(),D['CG'].get_coord()),1),
        chi1_dfg_phe=round(dih(F['N'].get_coord(),F['CA'].get_coord(),F['CB'].get_coord(),F['CG'].get_coord()),1),
        phe_ring_centroid_to_his_ring_centroid=round(float(np.linalg.norm(cen(F,['CG','CD1','CD2','CE1','CE2','CZ'])-cen(H,['CG','ND1','CD2','CE1','NE2']))),2))

refs=[dfg_geom('1ATP','E',166), dfg_geom('1CDK','A',166), dfg_geom('2GQG','A',381), dfg_geom('2GQG','B',381)]
abl=[]
for e in ['1IEP','1OPJ','2HYY','3K5V']:
    for ch in p.get_structure(e,f'/app/data/raw/pdb/{e}.cif')[0]:
        if any(r.id[0]=='H_STI' for r in ch):
            off = 19 if e in ('1OPJ','3K5V') else 0
            abl.append(dfg_geom(e,ch.id,381+off))
print("== DFG geometry ==")
for r in refs+abl: print(r)

# --- Shrake-Rupley SASA for ligand alone vs in complex
def sphere_points(n=960):
    i=np.arange(n)+0.5; phi=np.arccos(1-2*i/n); theta=np.pi*(1+5**0.5)*i
    return np.c_[np.cos(theta)*np.sin(phi), np.sin(theta)*np.sin(phi), np.cos(phi)]
SP=sphere_points()
RAD={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8,'CL':1.75,'H':1.2}
def sasa(atoms_xyz_elem, probe=1.4, center_atoms=None):
    # surface area is computed only for the first len(center_atoms) atoms (default: all); all atoms act as occluders
    xyz=np.array([a[0] for a in atoms_xyz_elem]); el=[a[1] for a in atoms_xyz_elem]
    ncent=len(xyz) if center_atoms is None else center_atoms
    rad=np.array([RAD.get(e.upper(),1.7) for e in el])+probe
    out=0.0
    for i,(x,r) in enumerate(list(zip(xyz,rad))[:ncent]):
        pts=x+SP*r
        d=np.linalg.norm(pts[:,None,:]-xyz[None,:,:],axis=2)
        clash=(d < rad[None,:]-1e-6); clash[:,i]=False
        frac=1-clash.any(axis=1).mean()
        out+=4*math.pi*r*r*frac
    return out
print("\n== ligand burial ==")
bur=[]
for e in ['1IEP','1OPJ','2HYY','3K5V']:
    for ch in p.get_structure(e,f'/app/data/raw/pdb/{e}.cif')[0]:
        lig=[r for r in ch if r.id[0]=='H_STI']; 
        if not lig: continue
        L=[(a.get_coord(),a.element) for a in lig[0] if a.element!='H']
        P=[(a.get_coord(),a.element) for r in ch if r.id[0]==' ' for a in r if a.element!='H']
        alone=sasa(L); comp=sasa(L+P, center_atoms=len(L))
        bur.append(dict(entry=e,chain=ch.id,sasa_alone_A2=round(alone,1),sasa_complex_A2=round(comp,1),buried_fraction=round(1-comp/alone,3)))
for b in bur: print(b)

# --- ligand RMSD across entries after CA superposition on shared residues
print("\n== imatinib heavy-atom RMSD across entries (chain A) ==")
entries=['1IEP','1OPJ','2HYY','3K5V']
ligs={}; cas={}
for e in entries:
    ch=p.get_structure(e,f'/app/data/raw/pdb/{e}.cif')[0]['A']
    off=19 if e in ('1OPJ','3K5V') else 0
    lig=[r for r in ch if r.id[0]=='H_STI'][0]
    ligs[e]=np.array([a.get_coord() for a in lig if a.element!='H'])
    cas[e]={(r.id[1]-off):r['CA'].get_coord() for r in ch if r.id[0]==' ' and r.has_id('CA')}
pairs=[]
for a,b in itertools.combinations(entries,2):
    shared=sorted(set(cas[a])&set(cas[b]) & set(range(240,500)))
    X=np.array([cas[a][i] for i in shared]); Y=np.array([cas[b][i] for i in shared])
    Xc=X-X.mean(0);Yc=Y-Y.mean(0); U,S,Vt=np.linalg.svd(Yc.T@Xc); R=U@Vt
    if np.linalg.det(R)<0: U[:,-1]*=-1; R=U@Vt
    ca_rmsd=np.sqrt((((Yc@R)-Xc)**2).sum(1).mean())
    # ligand atoms ordered identically by name
    la=p.get_structure(a,f'/app/data/raw/pdb/{a}.cif')[0]['A']; lb=p.get_structure(b,f'/app/data/raw/pdb/{b}.cif')[0]['A']
    La=[x for x in [r for r in la if r.id[0]=='H_STI'][0] if x.element!='H']; Lb=[x for x in [r for r in lb if r.id[0]=='H_STI'][0] if x.element!='H']
    A=np.array([x.get_coord() for x in La]); B=np.array([x.get_coord() for x in Lb])
    # atom-name matched alignment: recompute using same order as names
    names_a=[x.get_id() for x in La]; names_b=[x.get_id() for x in Lb]
    assert names_a==names_b
    # superposition transform derived from CA fit of a->b: apply to A
    # proper transform: map a coords into b frame: (X - meanX) @ R + meanY
    A_in_b=(A-X.mean(0))@R.T+Y.mean(0)
    lig_rmsd=np.sqrt(((A_in_b-B)**2).sum(1).mean())
    pairs.append(dict(pair=f"{a}_vs_{b}", n_ca=len(shared), ca_rmsd_A=round(float(ca_rmsd),2), lig_heavy_rmsd_A=round(float(lig_rmsd),2)))
    print(pairs[-1])
json.dump(dict(dfg=refs+abl, burial=bur, rmsd=pairs), open('/app/analysis/tables/structure_conformation.json','w'), indent=1)
