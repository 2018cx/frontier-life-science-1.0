#!/usr/bin/env python3
"""Superimpose H1N1 and influenza B PA endonuclease structures using sequence-aligned C-alpha pairs, report CA and ligand RMSD."""
import json, numpy as np
from Bio import Align
from Bio.PDB import PDBParser
# reference sequences, with coords indexed by UniProt positions
A=next(r['Sequence'] for r in json.load(open('/app/analysis/data/uniprot_pa_A_all.json')) if r['Entry']=='C3W5S0')
B=next(r['Sequence'] for r in json.load(open('/app/analysis/data/uniprot_pa_B_all.json')) if r['Entry']=='Q5V8Z9')
al=Align.PairwiseAligner(); al.mode='global'; al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62'); al.open_gap_score=-12; al.extend_gap_score=-2; al.target_end_gap_score=-2; al.query_end_gap_score=-2
align=al.align(A[:210],B[:210])[0]
pairs=[]; ia=-1; ib=-1
for x,y in zip(str(align[0]),str(align[1])):
 if x!='-':ia+=1
 if y!='-':ib+=1
 if x!='-' and y!='-' and x==y: pairs.append((ia+1,ib+1))
def load(pid):
 s=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0]
 ch=s['A']; ca={r.id[1]:r['CA'].coord.astype(float) for r in ch if r.id[0]==' ' and 'CA' in r}
 lig=next(r for r in ch if r.resname=='E4Z'); la={a.name:a.coord.astype(float) for a in lig if a.element!='H'}
 return ca,la
caA,laA=load('6FS6'); caB,laB=load('6FS8')
common=[(pa,pb) for pa,pb in pairs if pa in caA and pb in caB and 1<=pa<=192]
PA=np.array([caA[pa] for pa,pb in common]); PB=np.array([caB[pb] for pa,pb in common])
Ac=PA-PA.mean(0); Bc=PB-PB.mean(0)
U,S,Vt=np.linalg.svd(Ac.T@Bc); R=Vt.T@U.T
if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
rms=float(np.sqrt(np.mean(np.sum((Ac@R.T-Bc)**2,axis=1))))
# ligand RMSD in the protein superposition frame (transform A ligand to B frame)
names=sorted(set(laA)&set(laB))
LA=(np.array([laA[n] for n in names])-PA.mean(0))@R.T
LB=np.array([laB[n] for n in names])-PB.mean(0)
lig_rms=float(np.sqrt(np.mean(np.sum((LA-LB)**2,axis=1))))
# same pocket core residues across aligned 208 columns
print('aligned identical CA pairs used for alignment:',len(common),'CA_RMSD_A',round(rms,3))
print('ligand_common_atoms',len(names),'ligand_RMSD_after_domain_superposition_A',round(lig_rms,3))
# compute pocket CA RMSD for conserved pocket positions in paired alignment
pocketA={20,21,24,26,34,37,38,41,43,46,49,50,78,80,108,119,120,121,130,134}
sel=[]
i=-1;j=-1
for x,y in zip(str(align[0]),str(align[1])):
 if x!='-':i+=1
 if y!='-':j+=1
 if x!='-' and y!='-' and i+1 in pocketA and i+1 in caA and j+1 in caB: sel.append((i+1,j+1))
pca=[(pa,pb) for pa,pb in sel if pa<=192]
if pca:
 PAp=np.array([caA[pa] for pa,pb in pca]); PBp=np.array([caB[pb] for pa,pb in pca]);
 # evaluate after full-domain superposition above
 moved=(PAp-PA.mean(0))@R.T; target=PBp-PB.mean(0)
 print('pocket_CA_pairs',len(pca),'pocket_CA_RMSD_A',round(float(np.sqrt(np.mean(np.sum((moved-target)**2,axis=1)))),3),'pairs',pca)
