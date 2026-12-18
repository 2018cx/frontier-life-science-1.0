from Bio.PDB import MMCIFParser
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/5YLV.cif')[0]['A']
res=[(r.id[1],r.resname) for r in s if r.id[0]==' ']
aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
ps=''.join(aa3[a] for _,a in res)
h=str(next(SeqIO.parse('/app/analysis/ATP4A.fasta','fasta')).seq)
a=Align.PairwiseAligner(); a.mode='global'; a.substitution_matrix=substitution_matrices.load('BLOSUM62'); a.open_gap_score=-10; a.extend_gap_score=-.5; a.end_gap_score=0
al=a.align(h,ps)[0]
# derive map using coordinates block boundaries
mapping={}
for k in range(len(al.coordinates[0])-1):
 i0=al.coordinates[0][k]; j0=al.coordinates[1][k]
 ln=min(al.coordinates[0][k+1]-i0,al.coordinates[1][k+1]-j0)
 for q in range(ln):
  pdbnum=res[j0+q][0]; mapping[pdbnum]=(i0+q+1,h[i0+q],ps[j0+q])
for n in [118,119,120,123,127,138,141,334,339,795,797,799,809,811,812,813,816]:
 print(n,mapping.get(n))
print('pdb813 maps human',mapping[813][0],mapping[813][1])
# number matches
match=sum(v[1]==v[2] for v in mapping.values())
print('aligned',len(mapping),'matches',match,'identity',match/len(mapping))
