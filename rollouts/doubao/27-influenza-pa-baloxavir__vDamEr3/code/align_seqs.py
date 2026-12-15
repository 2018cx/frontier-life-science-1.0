import os, json, time
from Bio import SeqIO
from pyfamsa import Aligner, Sequence
os.chdir(os.path.dirname(__file__))

def load(path, want):
    out={}
    for rec in SeqIO.parse(path,'fasta'):
        d=str(rec.description)
        if want=='A' and 'Influenza A virus' not in d: continue
        if want=='B' and 'Influenza B virus' not in d: continue
        s=str(rec.seq).upper()
        if not (700 <= len(s) <= 780): continue
        if set(s) - set('ACDEFGHIKLMNPQRSTVWY'): continue
        if want=='B' and ('polymerase PA' not in d and 'Polymerase acidic' not in d): continue
        out.setdefault(s, rec.id)
    return out

A=load('sequences/ncbi_PA_A.fasta','A')
B1=load('sequences/ncbi_PA_B.fasta','B')
B2=load('sequences/ncbi_PA_B_gene.fasta','B')
B={**B1,**B2}
# add UniProt references (anchor numbering)
for p,name in [('sequences/PA_A_Cal09_C3W5S0.fasta','UNIPROT_A_Cal09'),
               ('sequences/PA_B_Memphis03_Q5V8Z9.fasta','UNIPROT_B_Memphis')]:
    rec=next(SeqIO.parse(p,'fasta'))
    (A if 'Cal09' in name else B).setdefault(str(rec.seq).upper(), name)
print('unique A seqs:',len(A),' unique B seqs:',len(B))
json.dump({'n_unique_A':len(A),'n_unique_B':len(B)}, open('results/seq_counts.json','w'))

def famsa(seqdict, outpath):
    seqs=[Sequence(str(i).encode(), s.encode()) for i,(s,_) in enumerate(seqdict.items())]
    t=time.time(); al=Aligner(threads=4).align(seqs)
    keys=list(seqdict.keys())
    with open(outpath,'w') as fh:
        for i,s in enumerate(al):
            fh.write(f">{i}|{seqdict[keys[i]]}\n{bytes(s.sequence).decode()}\n")
    print(outpath,'aligned',len(seqs),'in',round(time.time()-t,1),'s; width',len(al[0].sequence))

famsa(A,'sequences/aligned_A.fasta')
famsa(B,'sequences/aligned_B.fasta')
famsa({**A,**B},'sequences/aligned_AB.fasta')
