from Bio.PDB import MMCIFParser, PPBuilder
from Bio.Align import PairwiseAligner
from Bio import SeqIO
import numpy as np, math
p=MMCIFParser(QUIET=True)
s=p.get_structure('5YLV','/app/analysis/5YLV.cif')[0]
model=s
# ligand chain C res 3 8WX
lig=list(model['A'][('H_8WX',1101,' ')])
# residues in protein within 5.5A of ligand
contacts=[]
for res in model.get_residues():
 if res.id[0] != ' ': continue
 best=(999,None,None)
 for a in res.get_atoms():
  for l in lig:
   d=a-l
   if d<best[0]: best=(d,a,l)
 if best[0] < 5.5:
  contacts.append((best[0],res.get_full_id()[2],res.id[1],res.get_resname(),best[1].name,best[2].name))
print('ligand atoms',len(lig),'contacts',len(contacts))
for x in sorted(contacts)[:40]: print('%.2f %s %d %s %s %s'%x)
# Cys813 and Cys reactive site distances
for cys in [813]:
 r=model['A'][(' ',cys,' ')]
 best=min((a-l,a.name,l.name) for a in r.get_atoms() for l in lig)
 print('Cys%d best'%cys,best[0],best[1],best[2],'SG closest',min((a-l,a.name,l.name) for a in r.get_atoms() if a.name=='SG' for l in lig))
# sequence from structure chain A
pp=PPBuilder().build_peptides(model['A']); seq=''.join(str(x.get_sequence()) for x in pp)
human=str(next(SeqIO.parse('/app/analysis/ATP4A.fasta','fasta')).seq)
# align human to structure seq
al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-0.5
A=al.align(human,seq)[0]
aligned=0; ident=0
for k in range(len(A.coordinates[0])-1):
    i0=A.coordinates[0][k]; j0=A.coordinates[1][k]
    ln=min(A.coordinates[0][k+1]-i0,A.coordinates[1][k+1]-j0)
    aligned += ln
    ident += sum(human[i0+q]==seq[j0+q] for q in range(ln))
print('human len',len(human),'struct mapped seq len',len(seq),'alignment identity',ident,'/',aligned)
print('human len',len(human),'struct mapped seq len',len(seq),'alignment identity',ident,'/',aligned)
