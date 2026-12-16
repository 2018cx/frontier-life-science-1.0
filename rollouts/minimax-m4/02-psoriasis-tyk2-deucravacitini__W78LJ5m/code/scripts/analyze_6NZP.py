#!/usr/bin/env python3
"""Independent coordinate analysis of RCSB 6NZP (TYK2 JH2 + LB7)."""
import json, math
import numpy as np
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.Data.IUPACData import protein_letters_3to1
from rdkit import Chem

PDB='/app/analysis/data/6NZP.pdb'
OUT='/app/analysis/results/6NZP_contacts.json'
parser=PDBParser(QUIET=True)
st=parser.get_structure('6NZP',PDB)
model=st[0]

def heavy(res):
    return [a for a in res if a.element!='H']
def dist(a,b): return float(np.linalg.norm(a.coord-b.coord))

def contacts(chain, cutoff=4.0):
    lig=next(r for r in chain if r.resname=='LB7')
    out=[]
    for res in chain:
        if res.id[0]!=' ': continue
        pairs=[]
        for pa in heavy(res):
            for la in heavy(lig):
                d=dist(pa,la)
                if d<=cutoff: pairs.append((d,pa.get_name(),la.get_name(),pa.element,la.element))
        if pairs:
            pairs.sort()
            out.append({'residue':f"{protein_letters_3to1[res.resname.capitalize()]}{res.id[1]}",
                        'resname':res.resname,'resid':res.id[1],
                        'min_distance_A':pairs[0][0],
                        'n_atom_pairs':len(pairs),
                        'closest_pairs':[{'distance_A':round(x[0],3),'protein_atom':x[1],'ligand_atom':x[2]} for x in pairs[:4]]})
    return sorted(out,key=lambda x:x['resid'])

def hbonds(chain, cutoff=3.5):
    lig=next(r for r in chain if r.resname=='LB7')
    out=[]
    for res in chain:
        if res.id[0]!=' ': continue
        for pa in heavy(res):
            for la in heavy(lig):
                if pa.element in ('N','O','S') and la.element in ('N','O','S'):
                    d=dist(pa,la)
                    if d<=cutoff:
                        out.append({'residue':f"{protein_letters_3to1[res.resname.capitalize()]}{res.id[1]}",
                                    'distance_A':round(d,3),'protein_atom':pa.get_name(),'ligand_atom':la.get_name(),
                                    'protein_element':pa.element,'ligand_element':la.element})
    return out

def sasa(chain):
    # isolate chain and assess ligand SASA free versus in complex
    lig=next(r for r in chain if r.resname=='LB7')
    sr=ShrakeRupley()
    sr.compute(chain,level='A')
    complex_sasa=float(lig['C1'].sasa) if False else float(sum(a.sasa for a in lig))
    # isolated ligand coordinates
    class L: pass
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model
    from Bio.PDB.Chain import Chain
    s=Structure('lig'); m=Model(0); c=Chain('L'); s.add(m); m.add(c)
    import copy
    c.add(copy.deepcopy(lig))
    sr.compute(s,level='A')
    free=float(sum(a.sasa for a in c[lig.id]))
    return complex_sasa,free

res={}
for cid in ['A','B']:
    ch=model[cid]
    cs,fs=sasa(ch)
    res[cid]={'contacts_4A':contacts(ch),'polar_contacts_3p5A':hbonds(ch),
              'ligand_sasa_complex_A2':cs,'ligand_sasa_free_A2':fs,
              'buried_fraction':1-cs/fs,'n_contact_residues':len(contacts(ch))}

# Kabsch-align chain B protein to A using common CA atoms, then compare ligand poses.
def ca_map(ch): return {r.id[1]:r['CA'].coord for r in ch if r.id[0]==' ' and 'CA' in r}
A=ca_map(model['A']); B=ca_map(model['B']); common=sorted(set(A)&set(B))
P=np.array([B[i] for i in common]); Q=np.array([A[i] for i in common])
pc=P.mean(0); qc=Q.mean(0)
H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H); D=np.eye(3)
if np.linalg.det(Vt.T@U.T)<0: D[-1,-1]=-1
R=Vt.T@D@U.T; t=qc-R@pc
prot_rmsd=float(np.sqrt(np.mean(np.sum(((P@R.T+t)-Q)**2,axis=1))))
# map ligand atoms by atom name
la=next(r for r in model['A'] if r.resname=='LB7'); lb=next(r for r in model['B'] if r.resname=='LB7')
names=sorted(set(a.get_name() for a in la if a.element!='H') & set(a.get_name() for a in lb if a.element!='H'))
X=np.array([lb[n].coord for n in names]); Y=np.array([la[n].coord for n in names])
Xt=X@R.T+t
lig_rmsd=float(np.sqrt(np.mean(np.sum((Xt-Y)**2,axis=1))))
res['interchain']={'common_CA_residues':len(common),'protein_CA_rmsd_A':prot_rmsd,
                   'ligand_heavy_atoms_compared':len(names),'ligand_pose_rmsd_A_after_protein_alignment':lig_rmsd}
# buried area and residue union
union=sorted(set(x['resid'] for x in res['A']['contacts_4A'])|set(x['resid'] for x in res['B']['contacts_4A']))
res['contact_residue_union']=union
res['contact_residue_union_labels']=[f"{protein_letters_3to1[next(r for r in model['A'] if r.id[0]==' ' and r.id[1]==i).resname.capitalize()]}{i}" for i in union]
json.dump(res,open(OUT,'w'),indent=1)
print(json.dumps(res,indent=1))
