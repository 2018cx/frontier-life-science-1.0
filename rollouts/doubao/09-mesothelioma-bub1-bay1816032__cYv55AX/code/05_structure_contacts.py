import numpy as np, gzip
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.vectors import calc_dihedral
S='/app/data/struct/'
p=PDBParser(QUIET=True)
s6=p.get_structure('6F7B', gzip.open(S+'6F7B.pdb.gz','rt'))
model=s6[0]
prot=[a for a in model.get_atoms() if a.get_parent().get_id()[0]==' ' and a.element!='H']
res=sorted({a.get_parent().get_id()[1] for a in prot})
print('protein residues (auth numbering):', res[0], '..', res[-1], 'count', len(res))
cvq=[a for a in model.get_atoms() if a.get_parent().get_resname()=='CVQ']
mg=[a for a in model.get_atoms() if a.get_parent().get_resname()=='MG']
print('CVQ atoms:', len(cvq), '| occupancy values:', sorted({round(a.get_occupancy(),2) for a in cvq}))
print('CVQ B-factor: mean=%.1f range %.1f-%.1f' % (np.mean([a.get_bfactor() for a in cvq]), min(a.get_bfactor() for a in cvq), max(a.get_bfactor() for a in cvq)))
ca_b=[a.get_bfactor() for a in prot if a.get_name()=='CA']
print('protein CA B-factor: mean=%.1f median=%.1f' % (np.mean(ca_b), np.median(ca_b)))
print('MG count:', len(mg))

# contacts
def dist(a,b): return np.linalg.norm(a.get_coord()-b.get_coord())
contacts={}
for la in cvq:
    for pa in prot:
        d=dist(la,pa)
        if d<=4.0:
            r=pa.get_parent()
            contacts.setdefault((r.get_id()[1], r.get_resname()), []).append((la.get_name(), pa.get_name(), round(d,2)))
print('\nprotein residues within 4.0 A of CVQ:')
for (rn,rn3),pairs in sorted(contacts.items()):
    mind=min(x[2] for x in pairs)
    print(f'  {rn3:3s} {rn:4d}  min={mind:4.2f}  pairs={pairs[:4]}')
# H-bond candidates (heavy N/O within 3.5 A)
print('\nH-bond candidates (<=3.5 A, N/O):')
for la in cvq:
    if la.element not in ('N','O'): continue
    for pa in prot:
        if pa.element not in ('N','O'): continue
        d=dist(la,pa)
        if d<=3.5:
            r=pa.get_parent()
            print(f"  CVQ {la.get_name():4s} - {r.get_resname():3s}{r.get_id()[1]:4d} {pa.get_name():4s}  d={d:.2f}")
# Mg distance to ligand
if mg:
    for m in mg:
        near=sorted([(dist(m,a), a.get_name()) for a in cvq])[:4]
        print('\nMG-CVQ nearest:', [(n,round(d,2)) for d,n in near])

# sequence motifs
seq=''
from Bio.PDB.Polypeptide import protein_letters_3to1
for r in model['A']:
    if r.get_id()[0]==' ':
        try: seq+=protein_letters_3to1[r.get_resname()]
        except: seq+='X'
first=res[0]
import re
for motif in ['GxGxxG','HRD','DFG']:
    for mt in re.finditer(motif.replace('x','.'), seq):
        print(f'motif {motif} at auth residues {first+mt.start()}-{first+mt.end()-1}')

# independent inhibitor structures: superimpose by CA, compare ligand centroids
def load_cif(f):
    return MMCIFParser(QUIET=True).get_structure(f, gzip.open(S+f+'.cif.gz','rt'))
ref_ca=[a for a in model.get_atoms() if a.get_name()=='CA']
ref_res={a.get_parent().get_id()[1]:a for a in ref_ca}
cvq_c=np.mean([a.get_coord() for a in cvq],axis=0)
for pdb in ['9RJ4','9RJ2']:
    st=load_cif(pdb)
    m=st[0]
    chain=[c for c in m.get_chains()]
    ch=chain[0]
    # ligand = largest non-polymer non-water residue
    ligs=[r for r in m.get_residues() if r.get_id()[0].startswith('H_') or (r.get_id()[0] not in (' ',) and r.get_resname() not in ('HOH','MG','ZN'))]
    ligs=[r for r in ligs if r.get_resname() not in ('HOH',)]
    lig=max(ligs, key=lambda r: len(list(r.get_atoms())))
    lat=[a for a in lig.get_atoms() if a.element!='H']
    lc=np.mean([a.get_coord() for a in lat],axis=0)
    ca=[a for a in m.get_atoms() if a.get_name()=='CA']
    ca_res={a.get_parent().get_id()[1]:a for a in ca}
    common=sorted(set(ref_res)&set(ca_res))
    P=np.array([ref_res[r].get_coord() for r in common]); Q=np.array([ca_res[r].get_coord() for r in common])
    Pc,Qc=P.mean(0),Q.mean(0)
    H=(Q-Qc).T@(P-Pc); U,S,Vt=np.linalg.svd(H); R=Vt.T@U.T
    if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
    lc_aligned=R@(lc-Qc)+Pc
    print(f'\n{pdb}: ligand {lig.get_resname()} ({len(lat)} atoms), CA-aligned on {len(common)} residues; '
          f'ligand centroid distance to CVQ centroid = {np.linalg.norm(lc_aligned-cvq_c):.2f} A')
