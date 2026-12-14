import gzip, sys
sys.path.insert(0,'/app/analysis/struct')
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner
import docklib as D
p=PDBParser(QUIET=True)
load=lambda f: p.get_structure('x', gzip.open(f,'rt'))[0]
bound=load('/app/data/raw/6UMG.pdb.gz')     # H,L erenumab bound (copy 1)
unbound=load('/app/data/raw/6UMH.pdb.gz')   # H,L erenumab unbound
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
pairs_all=[]; per={}
for ch in ('H','L'):
    mp=seqmap(unbound,ch,bound,ch); pairs=sorted(mp.items()); per[ch]=pairs
    fixed=[bound[ch][v]['CA'] for _,v in pairs]; moving=[unbound[ch][u]['CA'] for u,_ in pairs]
    s=Superimposer(); s.set_atoms(fixed,moving)
    print(f'{ch}: {len(pairs)} CA RMSD unbound(6UMH)->bound(6UMG) = {s.rms:.2f} A')
    pairs_all += [(ch,u,v) for u,v in pairs]
fixed=[bound[c][v]['CA'] for c,_,v in pairs_all]; moving=[unbound[c][u]['CA'] for c,u,_ in pairs_all]
s=Superimposer(); s.set_atoms(fixed,moving)
print(f'both chains (single rigid transform): {len(pairs_all)} CA RMSD = {s.rms:.2f} A')
