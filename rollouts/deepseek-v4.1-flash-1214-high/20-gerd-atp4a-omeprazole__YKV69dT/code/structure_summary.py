from Bio.PDB import MMCIFParser
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
import numpy as np
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/5YLV.cif')[0]
chain=s['A']
res=[(r.id[1],r.resname) for r in chain if r.id[0]==' ']
aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
ps=''.join(aa3[a] for _,a in res)
human=str(next(SeqIO.parse('/app/analysis/ATP4A.fasta','fasta')).seq)
aln=Align.PairwiseAligner(); aln.mode='global'; aln.substitution_matrix=substitution_matrices.load('BLOSUM62'); aln.open_gap_score=-10; aln.extend_gap_score=-0.5; aln.end_gap_score=0
al=aln.align(human,ps)[0]
map_h={}
for k in range(len(al.coordinates[0])-1):
 i0,j0=al.coordinates[0][k],al.coordinates[1][k]
 n=min(al.coordinates[0][k+1]-i0,al.coordinates[1][k+1]-j0)
 for q in range(n): map_h[res[j0+q][0]]=(int(i0+q+1),human[i0+q],ps[j0+q])
lig=list(chain[('H_8WX',1101,' ')])
contacts={}
for r in chain:
 if r.id[0]!=' ': continue
 best=min((a-l,a.name,l.name) for a in r for l in lig)
 if best[0]<5.5:
  mh=map_h.get(r.id[1])
  contacts[r.id[1]]=(best[0],r.resname,r.id[1],mh[0] if mh else None,best[1],best[2])
with open('/app/analysis/5YLV_contact_table.tsv','w') as o:
 o.write('pdb_resname\tpdb_resnum\thuman_resnum\tmin_distance_A\tpdb_atom\tligand_atom\n')
 for d,rn,n,hn,pa,la in sorted(contacts.values()): o.write(f'{rn}\t{n}\t{hn}\t{d:.3f}\t{pa}\t{la}\n')
cys=chain[(' ',813,' ')]; cdist=min(a-l for a in cys for l in lig)
print('aligned identities',sum(v[1]==v[2] for v in map_h.values()),'of',len(map_h))
print('pdb ligand 8WX contacts within 5.5 A',len(contacts))
print('pdb Cys813 maps human',map_h[813], 'nearest ligand distance',f'{cdist:.3f}','A')
# BEF',1107,' ') and Mg 1102 coordination to mapped catalytic Asp
for name,rid in [('BEF',(('H_BEF',1107,' '))),('MG',(('H_MG',1102,' ')))]:
 x=chain[rid]; d=min(a-b for a in chain[(' ',385,' ')] for b in x)
 print(name,'to pdb Asp385/human',map_h[385][0],f'{d:.3f}','A')
