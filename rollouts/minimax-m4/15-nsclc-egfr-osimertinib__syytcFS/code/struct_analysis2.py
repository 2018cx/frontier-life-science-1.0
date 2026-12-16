"""Second-pass structural analysis of osimertinib (CCD YY3) bound to EGFR kinase domains.
- same-chain Cys797 SG <-> acrylamide beta-carbon distances (covalent adduct test)
- heavy-atom contacts (<4.0 A) overall and with the gatekeeper (residue 790)
- ligand buried surface area (Shrake-Rupley, complex vs isolated ligand)
- ligand pose RMSD after superposition on kinase Ca atoms
"""
import json, numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley as SR
import warnings; warnings.filterwarnings('ignore')

ids = json.load(open('data/osimertinib_pdb_ids.json'))
parser = PDBParser(QUIET=True)

def find_atp_site_ligand(model):
    """Return (ligand residue, protein chain) for the YY3 copy closest to Met793."""
    cands=[]
    for ch in model:
        for res in ch:
            if res.resname.strip()=='YY3':
                cands.append((ch.id,res))
    prot_chains={ch.id: ch for ch in model}
    best=None
    for chid,res in cands:
        for pid,ch in prot_chains.items():
            r793=[r for r in ch if r.id[1]==793 and 'CA' in [a.name for a in r]]
            if r793:
                d=min(float(np.linalg.norm(a.coord-r793[0]['CA'].coord)) for a in res)
                if best is None or d<best[0]:
                    best=(d,res,ch)
    return best[1], best[2]

def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return R, P.mean(0), Q.mean(0)

rows=[]; poses={}
for pid in ids:
    s=parser.get_structure(pid, f'data/pdb/{pid}.pdb'); model=s[0]
    lig, ch = find_atp_site_ligand(model)
    rec=dict(pdb=pid, lig_chain=lig.parent.id, prot_chain=ch.id)
    bynum={r.id[1]: r for r in ch if r.id[0]==' '}
    rec['res790']=bynum[790].resname.strip() if 790 in bynum else None
    rec['res797']=bynum[797].resname.strip() if 797 in bynum else None
    rec['res858']=bynum[858].resname.strip() if 858 in bynum else None
    rec['res745_750']=''.join(bynum[i].resname.strip() for i in range(745,751) if i in bynum)
    sg_atoms=[a for a in bynum[797] if a.name=='SG'] if 797 in bynum else []
    if sg_atoms:
        sg=sg_atoms[0].coord
        dists={a.name: float(np.linalg.norm(a.coord-sg)) for a in lig}
        rec['min_dist_to_SG']=round(min(dists.values()),2)
        rec['atom_closest_to_SG']=min(dists, key=dists.get)
        rec['dist_SG_by_atom']={k:round(v,2) for k,v in sorted(dists.items(), key=lambda kv: kv[1])[:4]}
    else:
        rec['min_dist_to_SG']=None; rec['atom_closest_to_SG']=None; rec['dist_SG_by_atom']={}
    latoms=[a for a in lig if a.element!='H']
    nres=0; key_contacts={}; gate_min=None; gate_cnt=None
    for res in ch:
        if res.id[0]!=' ': continue
        ratoms=[a for a in res if a.element!='H']
        if not ratoms: continue
        dmin=min(float(np.linalg.norm(a.coord-b.coord)) for a in ratoms for b in latoms)
        if dmin<4.0:
            nres+=1
            if res.id[1] in (718,719,726,743,762,790,791,792,793,794,796,797,800,845,855,857,858):
                key_contacts[f'{res.resname.strip()}{res.id[1]}']=round(dmin,2)
        if res.id[1]==790:
            gate_min=round(dmin,2)
            gate_cnt=sum(1 for a in ratoms for b in latoms if np.linalg.norm(a.coord-b.coord)<4.5)
    rec['n_contact_residues']=nres
    rec['dist_gatekeeper']=gate_min
    rec['n_contacts_gatekeeper_4.5A']=gate_cnt
    rec['key_contacts']=key_contacts
    # SASA: ligand free vs in complex (protein chain + ligand only)
    sr=SR(); sr.compute(lig, level='A'); free=sum(a.sasa for a in lig)
    for a in lig: a.sasa=0
    sr2=SR(); sr2.compute(ch, level='A')
    bound=sum(a.sasa for a in lig)
    rec['lig_sasa_free']=round(free,1); rec['lig_sasa_bound']=round(bound,1)
    rec['buried_fraction']=round(1-bound/free,3)
    rows.append(rec)
    poses[pid]={a.name: a.coord for a in latoms}
    rec['_ca']={r.id[1]: r['CA'].coord for r in ch if r.id[0]==' ' and 'CA' in r}

ref='6JXT'; refrec=[x for x in rows if x['pdb']==ref][0]
print(f"{'pdb':6s} {'790':4s} {'858':4s} {'797':4s} {'cov':4s} {'d(SG-lig)':>9s} {'d790':>6s} {'n790':>5s} {'nres':>5s} {'buried':>7s} {'RMSDvs6JXT':>10s}")
for rec in rows:
    pid=rec['pdb']
    common=[r for r in range(712,861) if r in rec['_ca'] and r in refrec['_ca']]
    P=np.array([rec['_ca'][r] for r in common]); Q=np.array([refrec['_ca'][r] for r in common])
    R,cp,cq=kabsch(P,Q)
    names=[n for n in poses[pid] if n in poses[ref]]
    A=np.array([poses[pid][n] for n in names]); B=np.array([poses[ref][n] for n in names])
    A2=(A-cp)@R.T+cq
    rmsd=float(np.sqrt(((A2-B)**2).sum(1).mean()))
    rec['pose_rmsd_vs_6JXT']=round(rmsd,2)
    rec['n_ca_used']=len(common)
    rec['_ca_keep']=None
    cov='yes' if (rec['min_dist_to_SG'] is not None and rec['min_dist_to_SG']<2.2) else 'no'
    dsg = rec['min_dist_to_SG']; dsg = 'n/a' if dsg is None else f'{dsg:.2f}'
    print(f"{pid:6s} {rec['res790']:4s} {rec['res858']:4s} {rec['res797']:4s} {cov:4s} "
          f"{dsg:>9s} {rec['dist_gatekeeper']:6.2f} {rec['n_contacts_gatekeeper_4.5A']:5d} "
          f"{rec['n_contact_residues']:5d} {rec['buried_fraction']:7.3f} {rmsd:10.2f}")
for rec in rows: rec.pop('_ca', None)
json.dump(rows, open('out/struct_analysis2.json','w'), indent=1)
