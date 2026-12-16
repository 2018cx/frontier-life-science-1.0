from Bio.PDB import PDBParser
from Bio import SeqIO,Align
from Bio.PDB.Polypeptide import protein_letters_3to1
import numpy as np, json
p=PDBParser(QUIET=True); s=p.get_structure('x','/app/analysis/6F7B.pdb.dat'); c=s[0]['A']
res=[]; seq=[]
for r in c:
 if r.id[0]==' ':
  try: res.append(r); seq.append(protein_letters_3to1[r.resname])
  except: pass
pdbseq=''.join(seq); u=''.join(str(x.seq) for x in SeqIO.parse('/app/analysis/uniprot_fasta','fasta'))
a=Align.PairwiseAligner(); a.mode='global'; a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-5;a.extend_gap_score=-.5
al=a.align(u,pdbseq)[0]
# alignment object coordinates: map query positions
mapping={}
for (t0,t1),(q0,q1) in zip(*al.aligned):
 for k in range(t1-t0): mapping[q0+k]=t0+k
for i,r in enumerate(res):
 if r.id[1] in [801,819,821,830,834,837,849,850,852,864,866,867,868,869,921,924,945,946,947,969]:
  print(r.id[1],r.resname,'uniprot',mapping.get(i)+1 if i in mapping else None)
# ligand contacts unique residue list with min distance
lig=[r for r in c if r.resname=='CVQ'][0]; la=list(lig.get_atoms())
protatoms=[]
for r in res:
 for at in r: protatoms.append((r,at))
rows=[]
for r,at in protatoms:
 d=min(float(np.linalg.norm(at.coord-l.coord)) for l in la)
 if d<=5: rows.append((d,r.id[1],r.resname,at.name))
# per residue min
from collections import defaultdict
m=defaultdict(lambda:1e9)
for d,pos,nm,an in rows: m[(pos,nm)]=min(m[(pos,nm)],d)
print('\nresidues within 5A')
for (pos,nm),d in sorted(m.items(),key=lambda x:x[1]): print(pos,nm,round(d,3),'uni',mapping.get(pos-733)+1 if (pos-733) in mapping else None)
