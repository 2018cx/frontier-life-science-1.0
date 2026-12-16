#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1
import json
root='/app/analysis/data/'
parser=MMCIFParser(QUIET=True)
def seqres(sid,chain):
 s=parser.get_structure(sid,root+sid+'.cif')[0][chain]
 out=[]
 for r in s:
  if r.id[0]==' ' and r.resname.capitalize() in protein_letters_3to1:
   out.append((r.id[1],protein_letters_3to1[r.resname.capitalize()]))
 return out
rab=seqres('6JP5','A'); hum=seqres('8HMB','D')
rs=''.join(a for _,a in rab); hs=''.join(a for _,a in hum)
aligner=PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
al=aligner.align(rs,hs)[0]
# map rabbit sequence index -> human sequence index using aligned blocks
mapping={}
for (a0,a1),(b0,b1) in zip(al.aligned[0],al.aligned[1]):
 for k in range(a1-a0): mapping[a0+k]=b0+k
contacts=json.load(open('/app/analysis/results/structure_ligand_contacts.json'))['nifedipine-Cav1.1']['contacts_le_5A']
rabidx={n:i for i,(n,_) in enumerate(rab)}; humidx={i:n for i,(n,_) in enumerate(hum)}
rows=[]
for c in contacts:
 i=rabidx.get(c['resseq']); j=mapping.get(i) if i is not None else None
 if j is None: rows.append({**c,'human_resseq':None,'rabbit_aa':None,'human_aa':None,'identical':None}); continue
 rows.append({**c,'human_resseq':humidx[j],'rabbit_aa':rs[i],'human_aa':hs[j],'identical':rs[i]==hs[j]})
print('rabbit residues',len(rab),'human residues',len(hum),'alignment score',al.score)
print('global identity',sum(a==b for a,b in zip(al[0],al[1]) if a!='-' and b!='-'),'aligned non-gap',sum(a!='-' and b!='-' for a,b in zip(al[0],al[1])))
print('mapped contact rows')
for r in rows: print(r)
le4=[r for r in rows if r['min_distance']<=4.0]
print('contacts <=4A',len(le4),'identical',sum(bool(r['identical']) for r in le4),'fraction',sum(bool(r['identical']) for r in le4)/len(le4))
print('contacts <=5A',len(rows),'identical',sum(bool(r['identical']) for r in rows),'fraction',sum(bool(r['identical']) for r in rows)/len(rows))
json.dump({'rabbit_length':len(rab),'human_length':len(hum),'alignment_score':al.score,'contacts':rows},open('/app/analysis/results/cav11_nifedipine_contacts_mapped_to_cav12.json','w'),indent=1)
