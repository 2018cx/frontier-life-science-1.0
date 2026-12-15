import warnings, json, os
warnings.filterwarnings('ignore')
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.optimize import linear_sum_assignment
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Geometry import Point3D
DATA='/app/data'; RES='/app/proof/results'
parser=MMCIFParser(QUIET=True)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def fasta(p): return ''.join(l.strip() for l in open(p) if not l.startswith('>'))
R_seq=fasta(f'{DATA}/P30613-1.fasta'); L_seq=fasta(f'{DATA}/P30613-2.fasta')
def entity_seq(pid):
    dd=MMCIF2Dict(f'{DATA}/pdb/{pid}.cif'); return ''.join(AA3[m] for m in dd['_entity_poly_seq.mon_id'] if m in AA3)
def load(pid): return parser.get_structure(pid,f'{DATA}/pdb/{pid}.cif')
def heavy(r): return [a for a in r if a.element!='H']
def center(r): return np.mean([a.coord for a in heavy(r)],axis=0)
def ca(pid,chain='A'):
    m=next(load(pid).get_models()); return {r.id[1]:r['CA'].coord for r in m[chain] if r.id[0]==' ' and 'CA' in r}
def fit(src,dst='9WDO',sc='A',dc='A'):
    c1,c2=ca(src,sc),ca(dst,dc); common=sorted(set(c1)&set(c2))
    P=np.array([c1[n] for n in common]); Q=np.array([c2[n] for n in common])
    Pc,Qc=P.mean(0),Q.mean(0); rot,_=Rotation.align_vectors(Q-Qc,P-Pc)
    f=lambda x: rot.apply(x-Pc)+Qc
    rmsd=float(np.sqrt(((f(P)-Q)**2).sum(1).mean()))
    return f,rmsd,len(common)
def rmsd_sets(P,Q):
    Pc,Qc=P.mean(0),Q.mean(0); rot,_=Rotation.align_vectors(Q-Qc,P-Pc)
    return float(np.sqrt(((rot.apply(P-Pc)-(Q-Qc))**2).sum(1).mean()))
res={}
# ---------- 1. conformational comparison (chain A) ----------
domains={'N_term(66-84)':range(66,85),'A_domain(85-160,263-433)':list(range(85,161))+list(range(263,434)),
         'B_domain(161-262)':range(161,263),'C_domain(434-574)':range(434,575)}
conf={}
for p1,p2 in [('9VXP','9WDO'),('9VXP','9WEZ'),('9WDO','9WEZ'),('9WDO','9W81'),('9WEZ','9W81'),
              ('9VXP','9W81'),('2VGB','9WDO'),('2VGB','9VXP'),('2VGB','9WEZ'),('2VGB','9W81')]:
    c1,c2=ca(p1),ca(p2); common=sorted(set(c1)&set(c2))
    row={'common_CA':len(common),'whole_chain':round(rmsd_sets(np.array([c1[n] for n in common]),np.array([c2[n] for n in common])),3)}
    for dn,pos in domains.items():
        idx=[n for n in common if n in pos]
        if len(idx)>20:
            row[dn]=round(rmsd_sets(np.array([c1[n] for n in idx]),np.array([c2[n] for n in idx])),3)
    conf[f'{p1}_vs_{p2}']=row
res['conformation_RMSD_corrected']=conf
# ---------- 2. pocket center overlap ----------
ref=next(load('9WDO').get_models())
wv2={r.parent.id:center(r) for c in ref for r in c if r.get_resname()=='WV2'}
overlap={}
for pid,lname in [('9WEZ','AFP'),('9W81','A1EVM')]:
    f,r0,n=fit(pid)
    mm=next(load(pid).get_models())
    cents=[(r.parent.id,center(r)) for c in mm for r in c if r.get_resname()==lname]
    near=[]
    for cid,v in cents:
        d,bk=min((np.linalg.norm(f(v)-w),k) for k,w in wv2.items())
        near.append({'lig_chain':cid,'nearest_WV2_chain':bk,'center_dist_A':round(float(d),2)})
    overlap[pid]={'ligand':lname,'chainA_align_RMSD':round(r0,3),'pairs':near}
# 8XFD internal WV2-FBP and WV2-OXL (same coordinate frame)
mm=next(load('8XFD').get_models())
def lcenters(name): return [center(r) for c in mm for r in c if r.get_resname()==name]
wv2_8=lcenters('WV2'); fbp_8=lcenters('FBP'); oxl_8=lcenters('OXL')
overlap['8XFD_internal']={'WV2_copies':len(wv2_8),'FBP_copies':len(fbp_8),'OXL_copies':len(oxl_8),
  'WV2_FBP_min_center_dist_A':round(float(min(np.linalg.norm(a-b) for a in wv2_8 for b in fbp_8)),2),
  'WV2_OXL_min_center_dist_A':round(float(min(np.linalg.norm(a-b) for a in wv2_8 for b in oxl_8)),2) if oxl_8 else None}
res['pocket_center_overlap']=overlap
# ---------- 3. mutant vs WT structural perturbation ----------
wt=ca('2VGB')
mut={}
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-0.5
_a=al.align(entity_seq('2VGB'),R_seq)[0]; c2u={}
for (a0,a1),(b0,b1) in zip(_a.aligned[0],_a.aligned[1]):
    for k in range(a1-a0): c2u[a0+k]=b0+k+1
for pid,pos in [('2VGF',384),('2VGG',479),('2VGI',486)]:
    sq=entity_seq(pid); ws=entity_seq('2VGB')
    diffs=[(c2u[i],ws[i],sq[i]) for i in range(min(len(sq),len(ws))) if ws[i]!=sq[i]]
    c=ca(pid); common=sorted(set(wt)&set(c))
    whole=rmsd_sets(np.array([c[n] for n in common]),np.array([wt[n] for n in common]))
    win=[n for n in common if abs(n-pos)<=8]
    local=rmsd_sets(np.array([c[n] for n in win]),np.array([wt[n] for n in win]))
    # functional site distances in WT
    mwt=next(load('2VGB').get_models()); ch=mwt['A']
    rc=center(ch[pos])
    lig={r.get_resname():r for c in mwt for r in c if c.id=='A' and r.get_resname() in ('PGA','FBP')}
    mut[pid]={'sequence_diffs_vs_WT':diffs,'whole_chain_CA_RMSD':round(whole,3),
              'local_pm8_CA_RMSD':round(local,3),
              'dist_to_active_site_PGA_A':round(float(np.linalg.norm(rc-center(lig['PGA']))),2),
              'dist_to_FBP_A':round(float(np.linalg.norm(rc-center(lig['FBP']))),2)}
res['mutant_vs_WT']=mut
# ---------- 4. 3D ligand identity via inferred-bond graph + canonical ranks ----------
wv2res=sorted([r for c in ref for r in c if r.get_resname()=='WV2'],key=lambda r:r.parent.id)[0]
atoms=[(a.element,a.coord) for a in heavy(wv2res)]
rw=Chem.RWMol()
for el,_ in atoms: rw.AddAtom(Chem.Atom(el))
conf3d=Chem.Conformer(len(atoms))
for i,(el,xyz) in enumerate(atoms): conf3d.SetAtomPosition(i,Point3D(*[float(v) for v in xyz]))
rw.AddConformer(conf3d)
xyz=np.array([x for _,x in atoms])
D=np.linalg.norm(xyz[:,None]-xyz[None],axis=-1)
for i in range(len(atoms)):
    for j in range(i+1,len(atoms)):
        if atoms[i][0]!='H' and D[i,j]<=1.9 and D[i,j]>0.5:
            rw.AddBond(i,j,Chem.BondType.SINGLE)
exp_mol=rw.GetMol()
pc=Chem.MolFromMolFile(f'{DATA}/mitapivat_3d.sdf',removeHs=True)
# bond-agnostic copy of pubchem mol
tpl=Chem.RWMol()
for a in pc.GetAtoms(): tpl.AddAtom(Chem.Atom(a.GetSymbol()))
for b in pc.GetBonds(): tpl.AddBond(b.GetBeginAtomIdx(),b.GetEndAtomIdx(),Chem.BondType.SINGLE)
tpl=tpl.GetMol()
import networkx as nx
def graph_labels(mol):
    G=nx.Graph()
    for a in mol.GetAtoms(): G.add_node(a.GetIdx(), el=a.GetSymbol())
    for b in mol.GetBonds(): G.add_edge(b.GetBeginAtomIdx(),b.GetEndAtomIdx())
    rings={n for ring in nx.cycle_basis(G) for n in ring}
    lab={n:(d['el'], n in rings) for n,d in G.nodes(data=True)}
    adj={n:list(G.neighbors(n)) for n in G.nodes}
    for _ in range(15):
        lab={n:(lab[n][0],lab[n][1],tuple(sorted(lab[k] for k in adj[n]))) for n in G.nodes}
    uniq=sorted(set(lab.values())); code={v:i for i,v in enumerate(uniq)}
    return [code[lab[n]] for n in sorted(G.nodes)], G
re_,Gexp=graph_labels(exp_mol); rt,Gtpl=graph_labels(tpl)
assert sorted(set(re_))==sorted(set(rt)), 'graph partitions differ'
uniq_ranks=[r for r in set(re_) if re_.count(r)==1]
ei=[i for i,r in enumerate(re_) if r in uniq_ranks]; ti=[i for i,r in enumerate(rt) if r in uniq_ranks]
P=xyz[ei]; Q=np.array([pc.GetConformer().GetAtomPosition(i) for i in ti])
Pc,Qc=P.mean(0),Q.mean(0); rot,_=Rotation.align_vectors(Q-Qc,P-Pc)
pairs=[]
for rk in sorted(set(re_)):
    e_idx=[i for i,r in enumerate(re_) if r==rk]; t_idx=[i for i,r in enumerate(rt) if r==rk]
    if len(e_idx)==1: pairs.append((e_idx[0],t_idx[0]))
    else:
        cost=np.zeros((len(e_idx),len(t_idx)))
        for a,i in enumerate(e_idx):
            pe=rot.apply(xyz[i]-Pc)+Qc
            for b,j in enumerate(t_idx):
                cost[a,b]=np.linalg.norm(pe-np.array(pc.GetConformer().GetAtomPosition(j)))
        ra,cb=linear_sum_assignment(cost)
        for a,b in zip(ra,cb): pairs.append((e_idx[a],t_idx[b]))
Pall=np.array([xyz[i] for i,j in pairs]); Qall=np.array([pc.GetConformer().GetAtomPosition(j) for i,j in pairs])
rmsd=rmsd_sets(Pall,Qall)
res['ligand_3d']={'inferred_bonds':exp_mol.GetNumBonds(),'template_bonds':tpl.GetNumBonds(),
                  'connected_components':len(Chem.GetMolFrags(exp_mol)),
                  'atom_count':exp_mol.GetNumAtoms(),'RMSD_vs_PubChem3D_A':round(rmsd,3),
                  'element_match':all(atoms[i][0]==pc.GetAtomWithIdx(j).GetSymbol() for i,j in pairs)}
json.dump(res,open(f'{RES}/structure_v3.json','w'),indent=1,
          default=lambda o:int(o) if isinstance(o,np.integer) else float(o) if isinstance(o,np.floating) else str(o))
print(json.dumps(res,indent=1,default=str)[:6500])
