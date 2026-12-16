#!/usr/bin/env python3
"""Align unique full-length influenza A/B PA proteins to type-specific references and
calculate N-terminal (reference positions 1-198) conservation."""
import hashlib, math, csv, gzip, sys, time
from collections import Counter, defaultdict
import pandas as pd
from Bio.Align import PairwiseAligner

N=198
refs={}
for typ,acc in [('A','C3W5S0'),('B','Q5V8Z9')]:
    refs[typ]=''.join(open(f'uniprot/{acc}.fasta').read().splitlines()[1:])
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1
aligner.open_gap_score=-5; aligner.extend_gap_score=-1

def map_alignment(ref,seq):
    al=aligner.align(ref,seq)[0]
    c=al.coordinates
    mapping={}
    for i in range(c.shape[1]-1):
        r0,r1=int(c[0,i]),int(c[0,i+1]); q0,q1=int(c[1,i]),int(c[1,i+1])
        if r1>r0 and q1>q0:
            for k in range(min(r1-r0,q1-q0)):
                mapping[r0+k]=q0+k
    chars=[]; matches=0; mapped=0
    for r in range(N):
        q=mapping.get(r)
        if q is None: chars.append('-')
        else:
            chars.append(seq[q]); mapped+=1; matches+=seq[q]==ref[r]
    return ''.join(chars),mapped/N,matches/mapped if mapped else 0

x=pd.read_csv('ncbi/pa_candidates.tsv',sep='\t')
x=x[x.sequence.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+')]
x['type']=x.organism.str.extract(r'Influenza ([AB]) virus',expand=False)
# retain duplicate record counts, but align each unique sequence once
grp=x.groupby(['type','sequence'],sort=False)
records=[]; t=time.time(); seen=0
for (typ,seq),g in grp:
    seen+=1
    aligned,cov,ident=map_alignment(refs[typ],seq)
    if cov<0.90 or ident<0.50: continue
    sid=hashlib.sha1((typ+seq).encode()).hexdigest()[:12]
    records.append(dict(sequence_id=sid,type=typ,record_count=len(g),representative_accession=g.accession.iloc[0],
                        representative_organism=g.organism.iloc[0],length=len(seq),nterm_coverage=cov,nterm_identity=ident,nterm_alignment=aligned))
    if seen%5000==0: print('aligned',seen,'kept',len(records),'sec',round(time.time()-t,1),flush=True)
out=pd.DataFrame(records)
out.to_csv('ncbi/pa_nterm_alignment.tsv.gz',sep='\t',index=False,compression='gzip')
print('unique clean candidates',seen,'QC-pass unique',len(out))
for typ,g in out.groupby('type'):
    print(typ,'unique',len(g),'records represented',int(g.record_count.sum()),'median identity',round(g.nterm_identity.median(),4),'min identity',round(g.nterm_identity.min(),4),'min coverage',round(g.nterm_coverage.min(),4))
    stats=[]
    for pos in range(1,N+1):
        col=g.nterm_alignment.str[pos-1]
        counts=Counter(col); nongap=sum(v for k,v in counts.items() if k!='-')
        recweights=defaultdict(float)
        for a,w in zip(g.nterm_alignment,g.record_count): recweights[a[pos-1]]+=w
        recn=sum(v for k,v in recweights.items() if k!='-')
        cons=counts.most_common(1)[0][0] if counts else '-'
        p=counts[cons]/nongap if nongap else 0
        ent=-sum((v/nongap)*math.log2(v/nongap) for k,v in counts.items() if k!='-' and v) if nongap else float('nan')
        reccons=max((k for k in recweights if k!='-'),key=lambda k:recweights[k]) if recn else '-'
        stats.append(dict(type=typ,position=pos,reference_aa=refs[typ][pos-1],n_unique_nongap=nongap,gap_fraction=counts.get('-',0)/len(g),
                         consensus=cons,consensus_fraction=p,entropy_bits=ent,
                         n_records_nongap=int(recn),record_consensus=reccons,record_consensus_fraction=recweights[reccons]/recn if recn else float('nan'),
                         substitutions=';'.join(f'{k}:{v}' for k,v in sorted(counts.items(),key=lambda z:(-z[1],z[0])) if k!='-')))
    pd.DataFrame(stats).to_csv(f'ncbi/pa_conservation_{typ}.tsv',sep='\t',index=False)
