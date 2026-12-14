import sys, gzip, warnings, time
warnings.filterwarnings("ignore"); sys.path.insert(0,'/app/analysis/struct')
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer, Selection
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
import docklib as D
p=PDBParser(QUIET=True); load=lambda f: p.get_structure('x',gzip.open(f,'rt'))[0]
rec=load('/app/data/raw/3N7S.pdb.gz'); fab=load('/app/data/raw/6UMH.pdb.gz'); nat=load('/app/data/raw/6UMG.pdb.gz')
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
m3C=unp_map(rec,'B','Q16602'); m3R=unp_map(rec,'C','O60894'); m6C=unp_map(nat,'C','Q16602'); m6R=unp_map(nat,'R','O60894')
d6={(m6C[r.id[1]],'C'):r['CA'] for r in D.res_of(nat['C']) if 'CA' in r and m6C.get(r.id[1]) and 23<=m6C[r.id[1]]<=133}
d6.update({(m6R[r.id[1]],'R'):r['CA'] for r in D.res_of(nat['R']) if 'CA' in r and m6R.get(r.id[1]) and 26<=m6R[r.id[1]]<=117})
d3={(m3C[r.id[1]],'C'):r['CA'] for r in D.res_of(rec['B']) if 'CA' in r and m3C.get(r.id[1]) and 23<=m3C[r.id[1]]<=133}
d3.update({(m3R[r.id[1]],'R'):r['CA'] for r in D.res_of(rec['C']) if 'CA' in r and m3R.get(r.id[1]) and 26<=m3R[r.id[1]]<=117})
common=sorted(set(d6)&set(d3)); sup=Superimposer(); sup.set_atoms([d6[k] for k in common],[d3[k] for k in common])
for a in Selection.unfold_entities(rec,'A'): a.transform(sup.rotran[0],sup.rotran[1])
t0=time.time()
clusters,rtab,ftab,raw,c0,pcen=D.dock(rec,('B','C'),fab,('H','L'),n_dirs=8,n_spins=6,n_tilts=3,return_raw=True)
print('poses generated:',len(raw),'in',round(time.time()-t0,1),'s')
# native Fab CA reference (H,L), matched by residue id to fab model
nat_ca={}
for ch in ('H','L'):
    for r in D.res_of(nat[ch]):
        if 'CA' in r: nat_ca[(ch,r.id[1])]=r['CA'].coord
ca_idx=[i for i,a in enumerate(D.heavy_atoms(('H','L'),fab)) if a.get_name()=='CA']
ca_keys=[(a.get_parent().get_parent().id,a.get_parent().id[1]) for a in D.heavy_atoms(('H','L'),fab) if a.get_name()=='CA']
keys=[k for k in ca_keys if k in nat_ca]; idx=[ca_idx[i] for i,k in enumerate(ca_keys) if k in nat_ca]
ref=np.array([nat_ca[k] for k in keys])
# subsample raw poses for speed
step=max(1,len(raw)//4000)
geo=[]
for score,contacts,clashes,ele,ap,R in raw[::step]:
    coords=(c0[idx]-pcen)@R.T+ap
    rms=float(np.sqrt(((coords-ref)**2).sum(1).mean()))
    geo.append((rms,score,contacts,clashes))
geo=pd.DataFrame(geo,columns=['caRMSD','score','contacts','clashes'])
print('\nsampling ceiling among',len(geo),'evaluated poses:')
print(geo.sort_values('caRMSD').head(5).to_string(index=False))
best=geo.loc[geo.caRMSD.idxmin()]
print('\nbest geometric pose: caRMSD=%.2f score=%.1f contacts=%d clashes=%d'%(best.caRMSD,best.score,best.contacts,best.clashes))
print('score rank of best-geometric pose: %d / %d (percentile %.2f)'%(
    int((geo.score>best.score).sum()+1), len(geo), 100*(geo.score>best.score).mean()))
print('top-scored pose geometry:', geo.sort_values('score',ascending=False).head(3)[['caRMSD','score','contacts','clashes']].to_string(index=False))
geo.to_csv('/app/analysis/struct/sampling_diagnostic.csv',index=False)
