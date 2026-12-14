import sys, time, gzip, warnings, json, copy
warnings.filterwarnings("ignore")
sys.path.insert(0,'/app/analysis/struct')
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser, Superimposer, Selection
from Bio.Align import PairwiseAligner
import docklib as D
p=PDBParser(QUIET=True)
load=lambda f: p.get_structure('x', gzip.open(f,'rt'))[0]
rec3n7s=load('/app/data/raw/3N7S.pdb.gz')     # B=CALCRL, C=RAMP1
fab6umh=load('/app/data/raw/6UMH.pdb.gz')     # H,L erenumab unbound
n1n8z=load('/app/data/raw/1N8Z.pdb.gz')       # A,B trastuzumab; C HER2
native=load('/app/data/raw/6UMG.pdb.gz')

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
m3C=unp_map(rec3n7s,'B','Q16602'); m3R=unp_map(rec3n7s,'C','O60894')
m6C=unp_map(native,'C','Q16602'); m6R=unp_map(native,'R','O60894')
d6={(m6C[r.id[1]],'C'):r['CA'] for r in D.res_of(native['C']) if 'CA' in r and m6C.get(r.id[1]) and 23<=m6C[r.id[1]]<=133}
d6.update({(m6R[r.id[1]],'R'):r['CA'] for r in D.res_of(native['R']) if 'CA' in r and m6R.get(r.id[1]) and 26<=m6R[r.id[1]]<=117})
d3={(m3C[r.id[1]],'C'):r['CA'] for r in D.res_of(rec3n7s['B']) if 'CA' in r and m3C.get(r.id[1]) and 23<=m3C[r.id[1]]<=133}
d3.update({(m3R[r.id[1]],'R'):r['CA'] for r in D.res_of(rec3n7s['C']) if 'CA' in r and m3R.get(r.id[1]) and 26<=m3R[r.id[1]]<=117})
common=sorted(set(d6)&set(d3))
sup=Superimposer(); sup.set_atoms([d6[k] for k in common],[d3[k] for k in common])
print(f'3N7S->6UMG receptor alignment: {len(common)} CA, RMSD {sup.rms:.2f} A')
for a in Selection.unfold_entities(rec3n7s,'A'): a.transform(sup.rotran[0],sup.rotran[1])

def contact_set(rec_tab, fab_coords, fab_tab, rec_map=None, fab_map=None):
    tree=cKDTree(rec_tab['coords']); s=set()
    for i,fc in enumerate(fab_coords):
        dd,ii=tree.query(fc)
        if dd<=5.0:
            fk=(fab_map or (lambda x:x))((fab_tab['ch'][i],fab_tab['rn'][i]))
            rk=(rec_map or (lambda x:x))((rec_tab['ch'][ii],rec_tab['rn'][ii]))
            s.add((fk[0],fk[1],rk[0],rk[1]))
    return s
def native_contacts(nat, nf, nr, rec_map=None, fab_map=None):
    fa=D.heavy_atoms(nf,nat); ra=D.heavy_atoms(nr,nat)
    tree=cKDTree([a.coord for a in ra]); s=set()
    for a in fa:
        dd,ii=tree.query(a.coord)
        if dd<=5.0:
            b=ra[ii]
            fk=(fab_map or (lambda x:x))((a.get_parent().get_parent().id,a.get_parent().id[1]))
            rk=(rec_map or (lambda x:x))((b.get_parent().get_parent().id,b.get_parent().id[1]))
            s.add((fk[0],fk[1],rk[0],rk[1]))
    return s
def evaluate(cluster, rec, fab, par_center, nat, nf, nr, rec_map=None, fab_map=None):
    R=cluster['R']; coords=(fab['coords']-par_center)@R.T+cluster['ap']
    dc=contact_set(rec,coords,fab,rec_map,fab_map)
    nc=native_contacts(nat,nf,nr,rec_map,fab_map)
    fn=len(nc&dc)/len(nc)
    # interface CA RMSD on native interface Fab residues
    ir={(c,r) for (c,r,_,_) in nc}
    nat_ca={}
    for ch in nf:
        for r in D.res_of(nat[ch]):
            if 'CA' in r: nat_ca[(ch,r.id[1])]=r['CA'].coord
    dock_ca={}
    inv={v:k for k,v in (fab_map or {}).items()}
    for i,nm in enumerate(fab['res']):
        if fab['res'][i].startswith('CA') and False: pass
    # build docked CA coords from atom table
    ca_idx=[i for i,a in enumerate(fab['res']) if False]
    # simpler: recompute CA positions
    from Bio.PDB import Selection as Sel
    # use atom table CA rows
    is_ca=np.array([False]*len(fab['coords']))
    # atom names not stored; rebuild via original atoms ordering matches heavy_atoms()
    return fn, dc, nc, coords
def par_center(model, fch):
    cdr=D.cdr_residues(model,fch[0],fch[1])
    ats=[a for a in D.heavy_atoms(fch,model) if f'{a.get_parent().get_parent().id}{a.get_parent().id[1]}' in cdr]
    return np.mean([a.coord for a in ats],axis=0)
def irmsd_from_coords(fab_model, fch, cluster, par_center, nat, nf, fab_map=None, nat_interface_res=None):
    R=cluster['R']
    # CA atoms in same order as heavy_atoms
    cas=[(a.get_parent().get_parent().id,a.get_parent().id[1],a.coord) for ch in fch for r in D.res_of(fab_model[ch]) if 'CA' in r for a in [r['CA']]]
    inv={v:k for k,v in (fab_map or {}).items()}
    ds=[]
    for ch,rn,coord in cas:
        nch=inv.get((ch,rn),(ch,rn))[0] if fab_map else ch
        key=(nch,rn)
        if key in nat_interface_res and key in {(c,r.id[1]) for c in nf for r in D.res_of(nat[c]) if 'CA' in r}:
            ncoord=nat[nch][rn]['CA'].coord
            dc=(coord-par_center)@R.T+cluster['ap']
            ds.append(np.linalg.norm(dc-ncoord))
    return float(np.sqrt(np.mean(ds))) if ds else np.nan
def run_pair(name, receptor_model, rch, fab_model, fch, pc, nat=None, nf=None, nr=None, rec_map=None, fab_map=None):
    t0=time.time()
    clusters,rec,fab=D.dock(receptor_model,rch,fab_model,fch,n_dirs=6,n_spins=5,n_tilts=3)
    rows=[]; best=None
    if nat is not None:
        nc=native_contacts(nat,nf,nr,rec_map,fab_map)
        nat_if={(c,r) for (c,r,_,_) in nc}
    for rank,c in enumerate(clusters):
        row=dict(pair=name,rank=rank+1,score=round(float(c['score']),2),contacts=c['contacts'],clashes=c['clashes'],ele=round(float(c['ele']),4))
        if nat is not None:
            fn,dc,_,coords=evaluate(c,rec,fab,pc,nat,nf,nr,rec_map,fab_map)
            irms=irmsd_from_coords(fab_model,fch,c,pc,nat,nf,fab_map,nat_if)
            if fn>=0.5 and irms<=1.0: cls='high'
            elif fn>=0.3 and irms<=2.0: cls='medium'
            elif fn>=0.1 and irms<=4.0: cls='acceptable'
            else: cls='incorrect'
            row.update(Fnat=round(fn,3),iRMSD=round(irms,2),CAPRI=cls)
            rank_cls=['incorrect','acceptable','medium','high']
            if best is None or rank_cls.index(cls)>=rank_cls.index(best[0]): best=(cls,fn,irms,rank+1)
        rows.append(row)
    print(f'-- {name}: {round(time.time()-t0,1)}s | best {best}')
    return pd.DataFrame(rows),best
pc_ere=par_center(fab6umh,('H','L')); pc_tra=par_center(n1n8z,('B','A'))
allres=[]; summary=[]
df,b=run_pair('erenumab_vs_CGRPR', rec3n7s,('B','C'), fab6umh,('H','L'), pc_ere, native,('H','L'),('C','R'),
              rec_map=lambda k:('C' if k[0]=='B' else 'R',k[1]))
allres.append(df); summary.append(('erenumab_vs_CGRPR',b,float(df.score.iloc[0])))
df,b=run_pair('trastuzumab_vs_CGRPR', rec3n7s,('B','C'), n1n8z,('B','A'), pc_tra)
allres.append(df); summary.append(('trastuzumab_vs_CGRPR',None,float(df.score.iloc[0])))
df,b=run_pair('erenumab_vs_HER2', n1n8z,('C',), fab6umh,('H','L'), pc_ere)
allres.append(df); summary.append(('erenumab_vs_HER2',None,float(df.score.iloc[0])))
df,b=run_pair('trastuzumab_vs_HER2', n1n8z,('C',), n1n8z,('B','A'), pc_tra, n1n8z,('B','A'),('C',))
allres.append(df); summary.append(('trastuzumab_vs_HER2',b,float(df.score.iloc[0])))
res=pd.concat(allres,ignore_index=True); res.to_csv('/app/analysis/struct/docking_results.csv',index=False)
print('\n=== top cluster per pair ==='); print(res.groupby('pair').first().to_string())
json.dump([{'pair':s[0],'best_CAPRI':(s[1][0] if s[1] else None),'best_Fnat':(round(s[1][1],3) if s[1] else None),
            'best_iRMSD':(round(s[1][2],2) if s[1] else None),'best_rank':(s[1][3] if s[1] else None),'top_score':s[2]} for s in summary],
          open('/app/analysis/struct/docking_summary.json','w'),indent=1)
