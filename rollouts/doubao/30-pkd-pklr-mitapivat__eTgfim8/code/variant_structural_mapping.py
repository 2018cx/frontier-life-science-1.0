import warnings, json, os
warnings.filterwarnings('ignore')
import numpy as np
from scipy.spatial.transform import Rotation
from Bio.PDB.MMCIFParser import MMCIFParser
parser=MMCIFParser(QUIET=True)
RES='/app/proof/results'
def load(pid): return parser.get_structure(pid, f'/app/data/pdb/{pid}.cif')
def heavy(res): return [a for a in res if a.element!='H']
def center(res): return np.mean([a.coord for a in heavy(res)],axis=0)
def ca(pid,chain):
    m=next(load(pid).get_models())
    return {r.id[1]:r['CA'].coord for r in m[chain] if r.id[0]==' ' and 'CA' in r}
def fit_map(src_pid, src_chain, dst_pid='9WDO', dst_chain='A'):
    c1=ca(src_pid,src_chain); c2=ca(dst_pid,dst_chain); common=sorted(set(c1)&set(c2))
    P=np.array([c1[n] for n in common]); Q=np.array([c2[n] for n in common])
    Pc,Qc=P.mean(0),Q.mean(0)
    rot,_=Rotation.align_vectors(Q-Qc, P-Pc)
    rmsd=float(np.sqrt(((rot.apply(P-Pc)-(Q-Qc))**2).sum(1).mean()))
    return lambda x: rot.apply(x-Pc)+Qc, rmsd, len(common)
# functional ligand centers mapped into 9WDO chain-A frame
ref=next(load('9WDO').get_models())
wv2=[center(r) for c in ref for r in c if r.get_resname()=='WV2']
f9WEZ=next(load('9WEZ').get_models())
fmap,r1,n1=fit_map('9WEZ','A')
afp=[fmap(center(r)) for c in f9WEZ for r in c if r.get_resname()=='AFP']
f2VGB=next(load('2VGB').get_models())
gmap,r2,n2=fit_map('2VGB','A')
pga=[gmap(center(r)) for c in f2VGB for r in c if r.get_resname()=='PGA']
print('alignment check 9WEZ->9WDO RMSD',round(r1,3),'n',n1,'| 2VGB->9WDO RMSD',round(r2,3),'n',n2)
# residue CA coords in 9WDO (chain A)
res_coords={}
for ch in ref:
    for r in ch:
        if r.id[0]==' ' and 'CA' in r and r.id[1] not in res_coords:
            res_coords[r.id[1]]=r['CA'].coord
def min_dist(pos, sites):
    if pos not in res_coords: return None
    return float(min(np.linalg.norm(res_coords[pos]-s) for s in sites))
pp=json.load(open(f'{RES}/protein_positions.json'))
miss=pp['missense_positions']; nons=pp['nonsense_positions']
rows=[]
for pos in sorted(set(miss)|set(nons)):
    dm,da,df=min_dist(pos,wv2),min_dist(pos,pga),min_dist(pos,afp)
    rows.append({'pos':pos,'kind':'missense' if pos in miss else 'nonsense',
                 'd_mitapivat':None if dm is None else round(dm,2),
                 'd_active_site':None if da is None else round(da,2),
                 'd_FBP_pocket':None if df is None else round(df,2)})
for r in rows: print(r)
# enrichment / permutation test on missense vs all structured residues
structured=[p for p in res_coords]
rng=np.random.default_rng(42)
def stats(positions, site, thr=10.0):
    ds=[d for d in (min_dist(p,site) for p in positions) if d is not None]
    return np.mean(ds), sum(d<=thr for d in ds)/len(ds)
perm={}
for label,site in [('mitapivat',wv2),('active_site',pga),('FBP',afp)]:
    obs_mean,obs_frac=stats(miss,site)
    rnd_means=[]; rnd_fracs=[]
    for _ in range(10000):
        draw=rng.choice(structured,size=len(miss),replace=False)
        m,f=stats(list(draw),site); rnd_means.append(m); rnd_fracs.append(f)
    p_mean=(1+sum(x<=obs_mean for x in rnd_means))/(10001)
    p_frac=(1+sum(x>=obs_frac for x in rnd_fracs))/(10001)
    perm[label]={'obs_mean_min_dist_A':round(float(obs_mean),2),
                 'random_mean_dist_A':round(float(np.mean(rnd_means)),2),
                 'obs_frac_within_10A':round(float(obs_frac),3),
                 'random_frac_within_10A':round(float(np.mean(rnd_fracs)),3),
                 'p_value_mean':round(float(p_mean),5),'p_value_fraction':round(float(p_frac),5)}
print('\npermutation tests (10,000 draws):')
print(json.dumps(perm,indent=1))
# how many PLP missense directly contact mitapivat pocket residues (9WDO pocket list)
wv2_pocket=set([69,70,73,354,357,358,396,397,431,432,433,434,436,437,440])
print('\nP/LP missense inside WV2 contact set:', sorted(set(miss)&wv2_pocket))
json.dump({'per_row':rows,'permutation':perm,
           'plp_in_mitapivat_pocket':sorted(set(miss)&wv2_pocket)},
          open(f'{RES}/variant_mapping.json','w'),indent=1)
