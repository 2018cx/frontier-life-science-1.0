import gzip, sys
sys.path.insert(0,'/app/analysis/struct')
import numpy as np
from Bio.PDB import PDBParser, Superimposer, Selection
from Bio.Align import PairwiseAligner
import docklib as D
from scipy.spatial import cKDTree
p=PDBParser(QUIET=True)
load=lambda f: p.get_structure('x', gzip.open(f,'rt'))[0]
native=load('/app/data/raw/6UMG.pdb.gz')   # bound erenumab (H,L) + receptor (C,R)
unbound=load('/app/data/raw/6UMH.pdb.gz')  # free erenumab Fab; chains H,L,h,l -> use H,L
def seqmap(sm,cs,tm,ct):
    s1=D.seq_of(sm[cs]); r1=[r.id[1] for r in D.res_of(sm[cs])]
    s2=D.seq_of(tm[ct]); r2=[r.id[1] for r in D.res_of(tm[ct])]
    al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-0.5
    a,b=al.align(s1,s2)[0][:2]; mp={}; i=j=0
    for x,y in zip(a,b):
        if x!='-': i+=1
        if y!='-': j+=1
        if x!='-' and y!='-': mp[r1[i-1]]=r2[j-1]
    return mp
# correct order: fixed = native 6UMG, moving = unbound 6UMH; per-chain, sequence-mapped
for ch in ('H','L'):
    mp=seqmap(unbound,ch,native,ch); pairs=sorted(mp.items())  # unbound id -> native id
    fixed=[native[ch][v]['CA'] for _,v in pairs]; moving=[unbound[ch][u]['CA'] for u,_ in pairs]
    s=Superimposer(); s.set_atoms(fixed, moving)
    for a in Selection.unfold_entities(unbound[ch],'A'): a.transform(s.rotran[0],s.rotran[1])
    x0=unbound[ch][pairs[0][0]]['CA'].coord; t0=native[ch][pairs[0][1]]['CA'].coord
    print(f'chain {ch}: {len(pairs)} CA, chain RMSD {s.rms:.2f}, overlay verify {np.linalg.norm(x0-t0):.2f} A')
def contacts(fab,rec):
    fa=D.heavy_atoms(('H','L'),fab); ra=D.heavy_atoms(('C','R'),rec)
    tree=cKDTree([a.coord for a in ra]); out=set()
    for a in fa:
        d,i=tree.query(a.coord)
        if d<=5.0:
            out.add((a.get_parent().get_parent().id,a.get_parent().id[1],
                     ra[i].get_parent().get_parent().id,ra[i].get_parent().id[1]))
    return out
nat=contacts(native,native); got=contacts(unbound,native)
Fnat=len(nat&got)/len(nat)
maps={ch:seqmap(unbound,ch,native,ch) for ch in ('H','L')}
iface={(c,r) for (c,r,_,_) in nat}
ds=[np.linalg.norm(unbound[c][maps[c][r]]['CA'].coord-native[c][r]['CA'].coord)
    for c,r in sorted(iface) if r in maps[c]]
iRMSD=float(np.sqrt(np.mean(ds)))
print(f'native residue-pair contacts={len(nat)} recovered={len(nat&got)} Fnat={Fnat:.3f}')
print(f'interface CA iRMSD={iRMSD:.2f} A over {len(ds)} interface residues')
cls=('high' if Fnat>=0.5 and iRMSD<=1 else 'medium' if Fnat>=0.3 and iRMSD<=2 else
     'acceptable' if Fnat>=0.1 and iRMSD<=4 else 'incorrect')
print('CAPRI class of rigid unbound->bound placement:',cls)
