from Bio import SeqIO
from collections import Counter
for group in ['A','B']:
 rec=list(SeqIO.parse(f'/app/analysis/{group}_PA.fasta','fasta'))
 print(group,'n',len(rec),'lengths',[len(x.seq) for x in rec])
 for p in [20,24,26,34,37,38,41,80,108,119,120,130,134]:
  # these are construct numbering, report raw motif manually
  pass
 # print first 150 residues of 5 sequences as raw observations
 for x in rec: print(x.id, str(x.seq[:140]))
