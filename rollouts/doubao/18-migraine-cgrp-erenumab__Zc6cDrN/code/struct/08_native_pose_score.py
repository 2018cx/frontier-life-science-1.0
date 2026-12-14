import gzip, sys
sys.path.insert(0,'/app/analysis/struct')
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer, Selection
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
import docklib as D
p=PDBParser(QUIET=True)
load=lambda f: p.get_structure('x', gzip.open(f,'rt'))[0]
rec=load('/app/data/raw/3N7S.pdb.gz')   # unbound receptor B=CALCRL,C=RAMP1
fab=load('/app/data/raw/6UMH.pdb.gz')   # unbound erenumab H,L
nat=load('/app/data/raw/6UMG.pdb.gz')   # native complex
def unp_map(model, chain, acc):
    seq=D.seq_of(model[chain]); ref=''.join(open(f'/app/data/raw/{acc}.fasta').read().split('\n')[1:])
    rn=[r.id[1] for r in D.res_of(model[chain])]
    al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-0.5
    a,b=al.align(seq,ref)[0][:2]; mp={}; ai=bi=0
    for x,y in zip(a,b):
        if x!='-': ai+=1
        if y!='-': bi+=1
        if x!='-' and y!='-': mp[rn[ai-1]]=bi
    return mp
m3C=unp_map(rec,'B','Q16602'); m3R=unp_map(rec,'C','O60894')
m6C=unp_map(nat,'C','Q16602'); m6R=unp_map(nat,'R','O60894')
d6={(m6C[r.id[1]],'C'):r['CA'] for r in D.res_of(nat['C']) if 'CA' in r and m6C.get(r.id[1]) and 23<=m6C[r.id[1]]<=133}
d6.update({(m6R[r.id[1]],'R'):r['CA'] for r in D.res_of(nat['R']) if 'CA' in r and m6R.get(r.id[1]) and 26<=m6R[r.id[1]]<=117})
d3={(m3C[r.id[1]],'C'):r['CA'] for r in D.res_of(rec['B']) if 'CA' in r and m3C.get(r.id[1]) and 23<=m3C[r.id[1]]<=133}
d3.update({(m3R[r.id[1]],'R'):r['CA'] for r in D.res_of(rec['C']) if 'CA' in r and m3R.get(r.id[1]) and 26<=m3R[r.id[1]]<=117})
common=sorted(set(d6)&set(d3))
sup=Superimposer(); sup.set_atoms([d6[k] for k in common],[d3[k] for k in common])  # fixed=native, moving=3N7S
for a in Selection.unfold_entities(rec,'A'): a.transform(sup.rotran[0],sup.rotran[1])
# align unbound Fab onto bound Fab (seq-mapped, per chain, fixed=native)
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
for ch in ('H','L'):
    mp=seqmap(fab,ch,nat,ch); pairs=sorted(mp.items())
    s=Superimposer(); s.set_atoms([nat[ch][v]['CA'] for _,v in pairs],[fab[ch][u]['CA'] for u,_ in pairs])
    for a in Selection.unfold_entities(fab[ch],'A'): a.transform(s.rotran[0],s.rotran[1])
# evaluate with the exact docklib scoring components
rtab=D.atom_table(D.heavy_atoms(('B','C'),rec)); ft=D.atom_table(D.heavy_atoms(('H','L'),fab))
tree=cKDTree(rtab['coords']); dlist,_=tree.query(ft['coords'],k=1,workers=-1)
contacts=int(((dlist>=2.3)&(dlist<=5.0)).sum()); clashes=int((dlist<2.0).sum())
score=contacts-1.5*clashes
# electrostatics as in docklib
qidx=np.where(ft['q']!=0)[0]; rq=np.where(rtab['q']!=0)[0]; recq=cKDTree(rtab['coords'][rq]); ele=0.0
for qi in qidx:
    nb=recq.query_ball_point(ft['coords'][qi],9.0)
    if not nb: continue
    glob=rq[np.array(nb)]; v=rtab['coords'][glob]-ft['coords'][qi]; r=np.linalg.norm(v,axis=1)
    ele+=np.sum(ft['q'][qi]*rtab['q'][glob]*np.exp(-0.126*r)/(80.0*r))
total=score+8.0*ele
# native contact recovery (Fnat) vs 6UMG
def contacts_of(fmodel,fch,rmodel,rch):
    fa=D.heavy_atoms(fch,fmodel); ra=D.heavy_atoms(rch,rmodel); t=cKDTree([a.coord for a in ra]); out=set()
    for a in fa:
        dd,ii=t.query(a.coord)
        if dd<=5.0: out.add((a.get_parent().get_parent().id,a.get_parent().id[1],ra[ii].get_parent().get_parent().id,ra[ii].get_parent().id[1]))
    return out
native_c=contacts_of(nat,('H','L'),nat,('C','R'))
# mapped unbound contacts use native chain letters after transforms (3N7S stays B,C; map to C,R)
got_raw=contacts_of(fab,('H','L'),rec,('B','C'))
got={('C' if c=='B' else 'R' if c=='C' else c, r, fc, fr) for (fc,fr,c,r) in got_raw}
got={(fc,fr,c,r) for (c,r,fc,fr) in got}
fnat=len(native_c&got)/len(native_c)
print('known-native arrangement built from unbound components (3N7S + 6UMH, aligned to 6UMG):')
print(f'  docklib score components: contacts={contacts} clashes={clashes} geometric={score:.1f} ele={ele:.4f} total={total:.2f}')
print(f'  Fnat vs 6UMG native contacts: {fnat:.3f} ({len(native_c&got)}/{len(native_c)})')
print('  for comparison, top docking clusters scored 202-232 (docking_results.csv) while Fnat=0.0')
