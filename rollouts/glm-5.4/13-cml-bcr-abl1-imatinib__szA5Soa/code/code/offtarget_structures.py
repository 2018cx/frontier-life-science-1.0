"""Imatinib (STI) binding mode in off-target kinase structures: contacts, H-bonds, DFG geometry (Asp chi1,
DFG-Phe..catalytic-His ring-centroid distance) and ligand burial. Entries come from the RCSB search of all entries
containing STI (pdb_STI_entries.json)."""
import warnings, math, json
warnings.filterwarnings('ignore')
import numpy as np
from Bio.PDB import MMCIFParser
resn3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
p = MMCIFParser(QUIET=True)
def dih(p0,p1,p2,p3):
    b0=p0-p1;b1=p2-p1;b2=p3-p2;b1n=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1n)*b1n;w=b2-np.dot(b2,b1n)*b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n,v),w),np.dot(v,w)))
def cen(r,a): return np.mean([x.get_coord() for x in r if x.get_id() in a],axis=0)
def sphere_points(n=960):
    i=np.arange(n)+0.5; phi=np.arccos(1-2*i/n); theta=np.pi*(1+5**0.5)*i
    return np.c_[np.cos(theta)*np.sin(phi), np.sin(theta)*np.sin(phi), np.cos(phi)]
SP=sphere_points(); RAD={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8}
def sasa(atoms, ncent):
    xyz=np.array([a[0] for a in atoms]); rad=np.array([RAD.get(a[1].upper(),1.7) for a in atoms])+1.4
    out=0.0
    for i,(x,r) in enumerate(list(zip(xyz,rad))[:ncent]):
        pts=x+SP*r; d=np.linalg.norm(pts[:,None,:]-xyz[None,:,:],axis=2)
        clash=(d<rad[None,:]-1e-6); clash[:,i]=False
        out+=4*math.pi*r*r*(1-clash.any(axis=1).mean())
    return out
rows=[]
for e in ['1T46','6JOL','4BKJ','3GVU','4R7I','1XBB','2OIQ','3HEC','2PL0']:
    s=p.get_structure(e, f'/app/data/raw/pdb/{e}.cif')[0]
    for ch in s:
        lig=[r for r in ch if r.id[0]=='H_STI']
        if not lig: continue
        lig=lig[0]; prot=[r for r in ch if r.id[0]==' ']
        rm={r.id[1]:r for r in prot}; seq={i:resn3.get(r.get_resname(),'X') for i,r in rm.items()}
        lxyz=np.array([a.get_coord() for a in lig if a.element!='H'])
        cand=[i for i in seq if seq[i]=='D' and seq.get(i+1)=='F' and seq.get(i+2)=='G']
        if not cand: print(e, ch.id, 'no DFG motif modelled; skipped'); continue
        d=min(cand, key=lambda i: np.linalg.norm(cen(rm[i+1],['CZ'])-lxyz.mean(0)))
        D=rm[d]; F=rm[d+1]
        his=[i for i in seq if seq[i]=='H' and d-30<i<d-10]
        H=rm[min(his, key=lambda i:abs(i-(d-20)))]
        hb=[]
        for a in lig:
            if a.element not in ('N','O'): continue
            for r in prot:
                for b in r:
                    if b.element not in ('N','O'): continue
                    dd=np.linalg.norm(a.get_coord()-b.get_coord())
                    if dd<3.5: hb.append(f"{resn3.get(r.get_resname(),'X')}{r.id[1]}:{b.get_id()}<-{a.get_id()}:{dd:.2f}")
        L=[(a.get_coord(),a.element) for a in lig if a.element!='H']; P=[(a.get_coord(),a.element) for r in prot for a in r if a.element!='H']
        alone=sasa(L,len(L)); comp=sasa(L+P,len(L))
        gate=[f"{resn3.get(r.get_resname(),'X')}{r.id[1]}" for r in prot if r.get_resname()=='THR' and min(np.linalg.norm(a.get_coord()-lxyz,axis=1).min() for a in r if a.element!='H')<4.0]
        row=dict(entry=e, chain=ch.id, dfg_asp=d, chi1_dfg_asp=round(dih(D['N'].get_coord(),D['CA'].get_coord(),D['CB'].get_coord(),D['CG'].get_coord()),1),
                 phe_his_centroid=round(float(np.linalg.norm(cen(F,['CG','CD1','CD2','CE1','CE2','CZ'])-cen(H,['CG','ND1','CD2','CE1','NE2']))),2),
                 buried_fraction=round(1-comp/alone,3), hbonds=hb, thr_in_4A=gate)
        rows.append(row); print(e, ch.id, 'DFG-Asp', d, 'chi1Asp', row['chi1_dfg_asp'], 'Phe-His', row['phe_his_centroid'], 'buried', row['buried_fraction'], 'Thr<4A', gate); print('    ', hb)
json.dump(rows, open('/app/analysis/tables/offtarget_structures.json','w'), indent=1)
