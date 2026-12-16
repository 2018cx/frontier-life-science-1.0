#!/usr/bin/env python3
"""Sequence-level analysis of KLKB1 versus human trypsin-like serine proteases.
Inputs: /app/data/raw/uniprot/*.fasta (canonical isoforms, UniProt FASTA).
Outputs: /app/analysis/tables/*.csv, /app/analysis/figures/*.png
All numbers printed are computed here from the FASTA files."""
import glob,os,re,json,itertools,pathlib
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
import pandas as pd,numpy as np
T=pathlib.Path('/app/analysis/tables'); T.mkdir(exist_ok=True,parents=True)
recs={}
for f in sorted(glob.glob('/app/data/raw/uniprot/*_P*.fasta')):
    if f.endswith('.json'): continue
    r=SeqIO.read(f,'fasta'); name=os.path.basename(f).split('_')[0]
    recs[name]=str(r.seq)
print('loaded',len(recs),'sequences:',', '.join(f'{k}({len(v)})' for k,v in recs.items()))
al=Align.PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'
def ident(a,b):
    s=al.align(a,b)[0]; n=s.lengths[0]; m=s.counts().identities
    return m,n,m/n
rows=[]
for a,b in itertools.combinations(recs,2):
    m,n,f=ident(recs[a],recs[b]); rows.append({'a':a,'b':b,'identities':m,'aln_len':n,'identity':f})
pd.DataFrame(rows).to_csv(T/'pairwise_identity_long.csv',index=False)
ids=pd.DataFrame(index=list(recs),columns=list(recs),dtype=float)
for a in recs:
    for b in recs:
        ids.loc[a,b]=1.0 if a==b else ident(recs[a],recs[b])[2]
ids.to_csv(T/'pairwise_identity.csv')
print('\npairwise global identity (BLOSUM62, gap open -11 / extend -1), KLKB1 row:')
print((ids.loc['KLKB1']*100).round(1).sort_values(ascending=False).to_string())
# catalytic triad and S1 pocket: locate by conserved motif around Ser195 (GDSGGP) and His57 (HV[A/G]CG)
def find_motif(s,motif):
    m=re.search(motif,s); return m
triad={}
for k,s in recs.items():
    m=re.search('G.DS(G|A)GP',s); ser=m.end()-4 if m else None   # Ser195 inside GDSGGP
    h=re.search('H.{1,2}C.G',s); his=h.start() if h else None
    d=re.search('D.{1,3}S?C.{1,3}G',s[ser:]) if ser else None
    asp=ser+d.start() if d else None
    triad[k]={'Ser195':ser,'His57':his,'Asp102':asp,'Ser_ctx':s[ser-3:ser+4] if ser else ''}
    print(k,triad[k])
json.dump(triad,open(T/'triad.json','w'),indent=1)
