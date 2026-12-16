#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Align import PairwiseAligner, substitution_matrices
import numpy as np,json
from scipy.spatial.distance import cdist
p=MMCIFParser(QUIET=True)
tn=p.get_structure('8ZML','/app/analysis/downloads/8ZML.cif')
pk=p.get_structure('1ATP','/app/analysis/downloads/1ATP.cif')
def protein_chains(model):
 out={}
 for ch in model:
  aa=[r for r in ch if is_aa(r,standard=True)]
  if len(aa)>150: out[ch.id]=(ch,aa,''.join({'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}.get(r.resname,'X') for r in aa))
 return out
tc=protein_chains(tn[0]); pc=protein_chains(pk[0]); print('TNIK protein chains',[(k,len(v[1])) for k,v in tc.items()]);print('PKA chains',[(k,len(v[1])) for k,v in pc.items()])
# pick longest chain each and global alignment with BLOSUM-like identity scoring
tkey=max(tc,key=lambda k:len(tc[k][1]));pkey=max(pc,key=lambda k:len(pc[k][1]))
tch,taa,tseq=tc[tkey];pch,paa,pseq=pc[pkey]
al=PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),
                   open_gap_score=-10,extend_gap_score=-.5)
ali=al.align(tseq,pseq)[0]
pairs=[]
for (ts,te),(ps,pe) in zip(*ali.aligned):
 for i,j in zip(range(ts,te),range(ps,pe)):
  if taa[i].has_id('CA') and paa[j].has_id('CA'):pairs.append((taa[i],paa[j]))
A=np.array([r1['CA'].coord for r1,r2 in pairs]);B=np.array([r2['CA'].coord for r1,r2 in pairs])
# Kabsch: rotate B onto A
ca=A.mean(0);cb=B.mean(0);H=(B-cb).T@(A-ca);U,S,Vt=np.linalg.svd(H);R=Vt.T@U.T
if np.linalg.det(R)<0:Vt[-1,:]*=-1;R=Vt.T@U.T
Bfit=(B-cb)@R.T+ca; rmsd=np.sqrt(((Bfit-A)**2).sum(1).mean())
# Iteratively discard sequence-aligned sites that are >5 A apart after a
# structural fit. This separates conserved structural correspondence from
# flexible loops and end regions.
for _ in range(5):
 keep=np.linalg.norm(Bfit-A,axis=1)<=5
 pairs=[p for p,k in zip(pairs,keep) if k]
 A=np.array([r1['CA'].coord for r1,r2 in pairs]);B=np.array([r2['CA'].coord for r1,r2 in pairs])
 ca=A.mean(0);cb=B.mean(0);H=(B-cb).T@(A-ca);U,S,Vt=np.linalg.svd(H);R=Vt.T@U.T
 if np.linalg.det(R)<0:Vt[-1,:]*=-1;R=Vt.T@U.T
 Bfit=(B-cb)@R.T+ca;rmsd=np.sqrt(((Bfit-A)**2).sum(1).mean())
print('ALIGNMENT',{'tnik_chain':tkey,'pka_chain':pkey,'structural_CA_pairs':len(pairs),'rmsd_A':rmsd})
# collect ligand coordinates
def ligand(model,resname):
 return [(ch.id,r) for ch in model for r in ch if r.resname==resname and r.id[0].startswith('H_')]
rents=ligand(tn[0],'A1D8H'); atps=ligand(pk[0],'ATP')
print('LIGANDS rentosertib',[(c,r.id[1],len(r)) for c,r in rents],'ATP',[(c,r.id[1],len(r)) for c,r in atps])
# contacts: hetero ligand to standard protein residues using heavy atoms only
def contacts(chain,res,cut=4.0):
 out=[]
 for rr in chain:
  if not is_aa(rr,standard=True):continue
  d=cdist([a.coord for a in res if a.element!='H'],[a.coord for a in rr if a.element!='H'])
  mn=float(d.min())
  if mn<=cut:out.append((rr.resname,rr.id[1],mn))
 return sorted(out,key=lambda x:x[2])
rch,rres=rents[0]
ct=contacts(tn[0][rch],rres)
print('RENTOSERTIB CONTACTS <=4A chain',rch,':',' '.join(f'{a}{i}({d:.2f})' for a,i,d in ct))
# locate ATP in PKA and contacts
ach,ares=atps[0]; act=contacts(pk[0][ach],ares)
print('ATP CONTACTS <=4A PKA:',' '.join(f'{a}{i}({d:.2f})' for a,i,d in act))
# transformed ATP comparison to rentosertib
rxyz=np.array([a.coord for a in rres if a.element!='H']);axyz=np.array([a.coord for a in ares if a.element!='H']);axyz=(axyz-cb)@R.T+ca
D=cdist(rxyz,axyz);nearest=D.min(1)
print('ATP-POCKET OVERLAP',json.dumps({'reattophore_centroid_distance_A':float(np.linalg.norm(rxyz.mean(0)-axyz.mean(0))),'rentosertib_atoms':len(rxyz),'rent_atom_to_ATP_median_nearest_A':float(np.median(nearest)),'rent_atom_to_ATP_max_nearest_A':float(nearest.max()),'fraction_within_3A':float((nearest<=3).mean())},indent=2))
# Determine residues in TNIK equivalent to PKA ATP contacts. Map positions by alignment strings.
tpos={i:taa[i].id[1] for i in range(len(taa))};ppos={j:paa[j].id[1] for j in range(len(paa))}
map_j_to_i={}
for (ts,te),(ps,pe) in zip(*ali.aligned):
 for i,j in zip(range(ts,te),range(ps,pe)):map_j_to_i[j]=i
pka_idx={i:j for j,i in ppos.items()}
equiv=[]
for aa,ii,dd in act:
 j=pka_idx.get(ii)
 if j in map_j_to_i:
  ti=map_j_to_i[j];equiv.append((taa[ti].resname,taa[ti].id[1],f'PKA {aa}{ii}',dd))
print('ATP-CONTACT RESIDUES EQUIVALENT IN MODELED TNIK:','; '.join(f'{a}{i}<-{p}' for a,i,p,d in equiv))
# Are those equivalent TNIK residues among rentosertib contacts?
rent_ids={i for a,i,d in ct}
print('SHARED CONTACT POSITIONS',[(a,i,p,d) for a,i,p,d in equiv if i in rent_ids])
# Mn to rent centroid distance after transform, supporting metal-site/ATP region proximity
mns=[]
for ch in pk[0]:
 for r in ch:
  if r.resname=='MN':
   xyz=np.array([a.coord for a in r]);mns.append((xyz-cb)@R.T+ca)
if mns:
 print('MN_eq_centroid_dist_to_rent_A',float(np.linalg.norm(mns[0].mean(0)-rxyz.mean(0))))
