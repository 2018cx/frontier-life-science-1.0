from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.Polypeptide import is_aa
import numpy as np,pandas as pd,json,gzip,xml.etree.ElementTree as ET
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from Bio.SeqIO import read
from Bio.Data.IUPACData import protein_letters_3to1_extended as conv3
from Bio import Align
chains={};resmap={};seqs={}
parser=PDBParser(QUIET=True)
for pdb in ['1IEP','2HYY']:
 st=parser.get_structure(pdb,f'analysis/data/{pdb}.pdb')
 model=st[0];chains[pdb]={ch.id:[r for r in ch if is_aa(r,standard=True)] for ch in model}
 residues=chains[pdb]['A'];resmap[pdb]={r.id[1]:r for r in residues}
 seq=''.join(conv3[r.get_resname().capitalize()] for r in residues);seqs[pdb]=seq
 print('PDB',pdb,'CHAINS',list(chains[pdb]),'MODELLED_RESIDUES',len(residues),'RANGE',residues[0].id[1],residues[-1].id[1])
 print('MISSING_LOOP',[i for i in range(381,385) if i not in resmap[pdb]])
 for chain_id in chains[pdb]:
  near=[]
  for r in model[chain_id]:
   if r.resname!='STI':continue
   for atom in r:
    for pr in chains[pdb][chain_id]:
     for pa in pr:
      if atom-pa<=4.0:near.append((pr.id[1],pr.resname,pa.name,atom.name,round(atom-pa,3)))
  print('STI_CHAIN',chain_id,'ID',r.id,'CONTACT_MIN_A',min((x[-1] for x in near),default=None),'NEAR_PROTEIN_RESIDUES',sorted(set((x[0],x[1]) for x in near)))
 # DFG angle: normal of the planes roughly on either side of Phe C-alpha reports peptide orientation.
 for chain_id in chains[pdb]:
  rs=chains[pdb][chain_id]
  try:
   asp=next(r for r in rs if r.id[1]==381);phe=next(r for r in rs if r.id[1]==382);gly=next(r for r in rs if r.id[1]==383)
   p0=asp['C'].coord;p1=phe['N'].coord;p2=phe['CA'].coord;p3=phe['C'].coord;p4=gly['N'].coord
   v1=p1-p2;v2=np.cross(p1-p2,p3-p2);v3=np.cross(p3-p2,p4-p3)
   print('DFG_CHAIN',chain_id,'N_CA_C_Phi_radians',np.degrees(np.arctan2(np.cross(v1,v2).dot(v3),v2.dot(v3))),'D_CA_F_CA_A',np.linalg.norm(asp['CA'].coord-phe['CA'].coord),'F_CA_G_CA_A',np.linalg.norm(phe['CA'].coord-gly['CA'].coord))
  except StopIteration:print('DFG_NOT_FULLY_OBSERVED',chain_id)
one=resmap['1IEP'];two=resmap['2HYY'];fixed=[];mobile=[]
for rid in sorted(set(one)&set(two)):
 if rid in list(range(247,312))+list(range(316,376)):
  fixed.append(one[rid]['CA']);mobile.append(two[rid]['CA'])
sup=Superimposer();sup.set_atoms(fixed,mobile)
print('CORE_ALIGNMENT_CA_N',len(fixed),'RMSD_A',sup.rms,'ROTATION',sup.rotran)
copy={rid:two[rid].copy() for rid in two};[sup.apply(r) for r in copy.values()]
print('DFG_GEOMETRY_AFTER_CORE_ALIGNMENT')
for nr in [381,382,383]:
 for pdb,rm in [('1IEP',one),('2HYY',copy)]:
  if nr not in rm:continue
  print(pdb,nr,{an:np.round(rm[nr][an].coord,2).tolist() for an in ['N','CA','C','O']})
for p,q in [(382,382),(381,381),(383,383)]:
 if p in one and q in copy:
  print('DFG_ATOM_DISTANCE',p,{an:round(float(np.linalg.norm(one[p][an].coord-copy[q][an].coord)),3) for an in ['N','CA','C','O']})
alu=read('analysis/data/ABL1_P00519.fasta','fasta')
aligner=Align.PairwiseAligner();aligner.mode='local';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-10;aligner.extend_gap_score=-.5
for pdb in ['1IEP','2HYY']:
 a=aligner.align(alu.seq,seqs[pdb])[0]
 matches=(np.array(list(str(a[0])))==np.array(list(str(a[1])))).sum()
 length=max(len(a[0]),len(a[1]))
 print('HUMAN_ALIGNMENT',pdb,'identity_in_alignment_pct',100*matches/length,'MATCHES',matches,'LENGTH',length,'ALIGNED_SCORE',a.score)
 print(str(a))
ref=Chem.SDMolSupplier('analysis/data/imatinib_cid5291.sdf',removeHs=False)[0];ref_no=Chem.RemoveHs(ref)
print('PUBCHEM_CANONICAL',Chem.MolToSmiles(ref_no),'ATOMS',ref.GetNumAtoms(),'WITHOUT_H',ref_no.GetNumAtoms(),'FORMULA',rdMolDescriptors.CalcMolFormula(ref_no))
for pdb in ['1IEP','2HYY']:
 atoms=[]
 for line in open(f'analysis/data/{pdb}.pdb'):
  if line.startswith('HETATM') and line[17:20].strip()=='STI' and line[21]=='A':atoms.append({'name':line[12:16].strip(),'element':line[76:78].strip()})
 obs={e:sum(1 for a in atoms if a['element']==e) for e in ['C','N','O','S']};expected={e:sum(1 for a in ref_no.GetAtoms() if a.GetSymbol()==e) for e in ['C','N','O','S']}
 print('IDENTITY',pdb,'OBSERVED_HEAVY_ELEMENT_COUNTS',obs,'PUBCHEM_COUNTS',expected,'SAME',obs==expected)
for pdb,num in [('1iep',7),('2hyy',8)]:
 path=f'analysis/data/raw_{num}.validation.xml.gz'
 text=gzip.open(path,'rt').read()
 print('VALIDATION',pdb)
 for term in ['duplicate','clash','Rfree','bond-outlier','rama-outlier','unsupported-ligand']:
  print(term,text.count(term))
 print(text[:700])
