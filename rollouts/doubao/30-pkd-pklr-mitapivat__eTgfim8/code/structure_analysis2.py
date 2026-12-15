import warnings, json, os
warnings.filterwarnings('ignore')
import numpy as np
from scipy.optimize import linear_sum_assignment
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

DATA='/app/data'; RES='/app/proof/results'
parser=MMCIFParser(QUIET=True)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def fasta_seq(p): return ''.join(l.strip() for l in open(p) if not l.startswith('>'))
R_seq=fasta_seq(f'{DATA}/P30613-1.fasta'); L_seq=fasta_seq(f'{DATA}/P30613-2.fasta')
def entity_seq(pid):
    d=MMCIF2Dict(f'{DATA}/pdb/{pid}.cif')
    return ''.join(AA3[m] for m in d['_entity_poly_seq.mon_id'] if m in AA3)
def load(pid): return parser.get_structure(pid, f'{DATA}/pdb/{pid}.cif')
def heavy(res): return [a for a in res if a.element!='H']
def center(res): return np.mean([a.coord for a in heavy(res)],axis=0)
def kabsch(P,Q):
    # align P onto Q; returns rotation R, translation t, rmsd (P@R+t ~ Q)
    Pc,Qc=P.mean(0),Q.mean(0); p,q=P-Pc,Q-Qc
    H=p.T@q; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d])
    R=Vt.T@D@U.T; t=Qc-R@Pc
    rmsd=float(np.sqrt((((P@R+t)-Q)**2).sum(1).mean()))
    return R,t,rmsd
def ca_coords(pid,chain='A'):
    m=next(load(pid).get_models()); ch=m[chain]
    return {r.id[1]:r['CA'].coord for r in ch if r.id[0]==' ' and 'CA' in r}
def lig_map(pid):
    m=next(load(pid).get_models())
    return sorted([(c.id,r.get_resname(),r) for c in m for r in c if r.id[0].startswith('H') or (r.id[0]!=' ' and r.get_resname() not in ('HOH',))], key=lambda x:(x[0],x[1]))

res2={}
# ---------- 1. 3D atom matching: 9WDO WV2 vs PubChem 3D ----------
m=next(load('9WDO').get_models())
wv2=sorted([r for c in m for r in c if r.get_resname()=='WV2'], key=lambda r:r.parent.id)[0]
exp=[(a.element, a.coord) for a in heavy(wv2)]
pc=Chem.MolFromMolFile(f'{DATA}/mitapivat_3d.sdf', removeHs=True)
pub_conf=pc.GetConformer()
pub=[(pc.GetAtomWithIdx(i).GetSymbol(), np.array(pub_conf.GetAtomPosition(i))) for i in range(pc.GetNumAtoms())]
def profile(atoms, idx):
    el,xyz=atoms[idx]
    return np.array(sorted(np.linalg.norm(xyz-xyz2) for j,(el2,xyz2) in enumerate(atoms) if j!=idx))
pairs=[]
for el in sorted(set(e for e,_ in exp)):
    ei=[i for i,(e,_) in enumerate(exp) if e==el]; pi=[i for i,(e,_) in enumerate(pub) if e==el]
    assert len(ei)==len(pi), (el,len(ei),len(pi))
    cost=np.zeros((len(ei),len(pi)))
    for a,i in enumerate(ei):
        pe=profile(exp,i)
        for b,j in enumerate(pi):
            pp=profile(pub,j)
            cost[a,b]=np.abs(pe-pp).mean()
    ri,ci=linear_sum_assignment(cost)
    for a,b in zip(ri,ci): pairs.append((ei[a],pi[b],float(cost[a,b])))
P=np.array([exp[i][1] for i,j,c in pairs]); Q=np.array([pub[j][1] for i,j,c in pairs])
R,t,rmsd=kabsch(P,Q)
# sanity: matched element identity
match_ok=all(exp[i][0]==pub[j][0] for i,j,c in pairs)
res2['ligand_3d_matching']={'n_heavy_matched':len(pairs),'elements_match':match_ok,
    'max_assignment_cost':round(max(c for _,_,c in pairs),3),
    'RMSD_9WDO_WV2_vs_PubChem3D_A':round(rmsd,3)}

# ---------- 2. cross-structure pocket overlap (own Kabsch) ----------
base='9WDO'; base_ca=ca_coords(base)
def align_to_base(pid, chain='A'):
    ca=ca_coords(pid,chain); common=sorted(set(base_ca)&set(ca))
    R,t,rmsd=kabsch(np.array([ca[n] for n in common]), np.array([base_ca[n] for n in common]))
    return R,t,len(common),rmsd
wv2_centers={r.parent.id:center(r) for c in m for r in c if r.get_resname()=='WV2'}
overlap={}
for pid,lname in [('9WEZ','AFP'),('9W81','A1EVM')]:
    R,t,n,ar=align_to_base(pid)
    mm=next(load(pid).get_models())
    cents=[center(r) for c in mm for r in c if r.get_resname()==lname]
    mapped=[R@v+t for v in cents]
    nearest=[]
    for v in mapped:
        d,bk=min((np.linalg.norm(v-w),k) for k,w in wv2_centers.items())
        nearest.append([round(float(d),2),bk])
    overlap[pid]={'ligand':lname,'n':len(cents),'align_CA':n,'align_RMSD':round(ar,3),
                  'nearest_WV2_center_dist_A':nearest}
# 8TBS HVI (AG-946) and 14CL 07T (TEPP-46): R/L numbering differ; use chain A then map L->R via seq alignment
from Bio import Align
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-0.5
ali=al.align(R_seq,L_seq)[0]; L2R={}
for (a0,a1),(b0,b1) in zip(ali.aligned[0],ali.aligned[1]):
    for k in range(a1-a0): L2R[b0+k+1]=a0+k+1  # L 1-based -> R 1-based
for pid,lname in [('8TBS','HVI'),('14CL','07T')]:
    mm=next(load(pid).get_models())
    chA=mm['A']
    Rm,t,n,ar=align_to_base(pid,'A') if pid=='8TBS' else (None,None,None,None)
    cents=[(c.id,r) for c in mm for r in c if r.get_resname()==lname]
    # use residue-based mapping: pocket residues of the ligand, then translate L nums to R
    rows=[]
    for cid,r0 in cents:
        lc=center(r0)
        contact_R=set()
        for c in mm:
            for rr in c:
                if rr.id[0]!=' ': continue
                d=min(np.linalg.norm(a.coord-b.coord) for a in heavy(r0) for b in heavy(rr))
                if d<=4.5:
                    pos=rr.id[1]
                    contact_R.add(L2R.get(pos,pos) if pid=='14CL' else pos)
        rows.append({'chain':cid,'pocket_residues_in_R_numbering':sorted(contact_R)})
    overlap[pid]={'ligand':lname,'copies':rows}
# FBP pocket from 9WEZ mapped residues (for reference list)
mm=next(load('9WEZ').get_models())
afp=[r for c in mm for r in c if r.get_resname()=='AFP'][0]
fbp_pocket=set()
for c in mm:
    for rr in c:
        if rr.id[0]!=' ': continue
        d=min(np.linalg.norm(a.coord-b.coord) for a in heavy(afp) for b in heavy(rr))
        if d<=4.5: fbp_pocket.add(rr.id[1])
res2['pocket_overlap_v2']=overlap
res2['FBP_pocket_residues_9WEZ']=sorted(fbp_pocket)
res2['WV2_pocket_residues_9WDO']=[69,70,73,354,357,358,396,397,431,432,433,434,436,437,440]
res2['pocket_disjointness']={'FBP_only':sorted(fbp_pocket-set(res2['WV2_pocket_residues_9WDO'])),
                             'WV2_only':sorted(set(res2['WV2_pocket_residues_9WDO'])-fbp_pocket),
                             'shared':sorted(fbp_pocket&set(res2['WV2_pocket_residues_9WDO']))}

# ---------- 3. mutant structures vs WT (2VGB) ----------
wt_seq=entity_seq('2VGB')
mut_check={}
for pid,expected in [('2VGF',384),('2VGG',479),('2VGI',486)]:
    sq=entity_seq(pid)
    diffs=[(i+1,wt_seq[i],sq[i]) for i in range(min(len(sq),len(wt_seq))) if wt_seq[i]!=sq[i]]
    mut_check[pid]={'diffs_vs_2VGB':diffs,'expected_pos':expected}
res2['mutant_sequence_check']=mut_check
# local structural perturbation
def chain_res(pid,chain='A'):
    mm=next(load(pid).get_models()); return mm[chain]
wt_ca=ca_coords('2VGB')
mut_local={}
for pid,pos in [('2VGF',384),('2VGG',479),('2VGI',486)]:
    ca=ca_coords(pid); common=sorted(set(wt_ca)&set(ca))
    R,t,whole=kabsch(np.array([ca[n] for n in common]),np.array([wt_ca[n] for n in common]))
    # local window +-8 residues CA RMSD after global align
    win=[n for n in common if abs(n-pos)<=8]
    loc=np.sqrt(((((np.array([ca[n] for n in win])@R+t)-np.array([wt_ca[n] for n in win]))**2).sum(1)).mean())
    # side chain heavy-atom RMSD at mutated residue
    wr=chain_res('2VGB')[pos]; mr=chain_res(pid)[pos]
    wa=sorted(heavy(wr),key=lambda a:a.name); ma=sorted(heavy(mr),key=lambda a:a.name)
    names=set(a.name for a in wa)&set(a.name for a in ma)
    wp=np.array([next(a.coord for a in wa if a.name==nm) for nm in sorted(names)])
    mp0=np.array([next(a.coord for a in ma if a.name==nm) for nm in sorted(names)])
    mp=mp0@R+t
    sc_rmsd=float(np.sqrt(((mp-wp)**2).sum(1).mean()))
    # distance from mutation to functional sites in WT
    wcenter=center(wr)
    mm=next(load('2VGB').get_models())
    ligs={r.get_resname():r for c in mm for r in c if r.get_resname() in ('PGA','FBP') and c.id=='A'}
    d_pga=float(np.linalg.norm(wcenter-center(ligs['PGA']))) if 'PGA' in ligs else None
    d_fbp=float(np.linalg.norm(wcenter-center(ligs['FBP']))) if 'FBP' in ligs else None
    in_wv2_pocket=pos in res2['WV2_pocket_residues_9WDO']
    mut_local[pid]={'pos':pos,'whole_chain_CA_RMSD_vs_WT':round(whole,3),
                    'local_CA_RMSD_pm8':round(float(loc),3),'shared_heavy_atoms':len(names),
                    'sidechain_heavy_RMSD_at_site':round(sc_rmsd,3),
                    'dist_to_active_site_PGA_A':round(d_pga,2) if d_pga else None,
                    'dist_to_FBP_pocket_A':round(d_fbp,2) if d_fbp else None,
                    'inside_mitapivat_pocket':in_wv2_pocket}
res2['mutant_vs_WT_structure']=mut_local

# ---------- 4. cross-method conformation: 2VGB crystal vs cryo-EM states ----------
conf={}
for pid in ['9VXP','9WDO','9WEZ','9W81']:
    ca=ca_coords(pid); common=sorted(set(wt_ca)&set(ca))
    R,t,rmsd=kabsch(np.array([ca[n] for n in common]),np.array([wt_ca[n] for n in common]))
    conf[pid]={'common_CA':len(common),'CA_RMSD_vs_2VGB':round(rmsd,3)}
res2['crystal_2VGB_vs_cryoEM']=conf

json.dump(res2, open(f'{RES}/structure_results2.json','w'), indent=1,
          default=lambda o: int(o) if isinstance(o,np.integer) else float(o) if isinstance(o,np.floating) else str(o))
print(json.dumps(res2,indent=1,default=str)[:7000])
