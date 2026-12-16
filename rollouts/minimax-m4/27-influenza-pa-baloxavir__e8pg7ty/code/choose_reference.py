import gzip
from Bio import SeqIO
from Bio.Seq import Seq
recs=list(SeqIO.parse('ncbi/h5n1_refs/pa_candidates.fasta','fasta'))
K=17
idx={}
for r in recs:
 s=str(r.seq).upper(); rc=str(Seq(s).reverse_complement())
 km=set(s[i:i+K] for i in range(len(s)-K+1))|set(rc[i:i+K] for i in range(len(rc)-K+1))
 idx[r.id]=km
reads=[]
with gzip.open('ena/PRJNA1416403/fastq/SRR37089511_1.fastq.gz','rt') as f:
 for n,line in enumerate(f):
  if n%4==1:
   reads.append(line.strip().upper())
   if len(reads)>=20000:break
for r in recs:
 hit=0
 km=idx[r.id]
 for s in reads:
  if any(s[i:i+K] in km for i in range(0,len(s)-K+1,5)): hit+=1
 print(r.id,len(r.seq),hit,hit/len(reads),r.description.split(' ',1)[1][:80])
