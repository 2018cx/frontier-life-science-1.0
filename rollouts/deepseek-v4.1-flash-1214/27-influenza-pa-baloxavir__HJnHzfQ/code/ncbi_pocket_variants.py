#!/usr/bin/env python3
"""Clean NCBI PA sample: alignment-based pocket and key variant counts."""
import json, collections
from Bio import Align
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def mapv(ref, query):
    qseg=query[:len(ref)]
    g=Align.PairwiseAligner(); g.mode='global'
    g.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
    g.open_gap_score=-11; g.extend_gap_score=-1; g.target_end_gap_score=-1; g.query_end_gap_score=-1
    a=g.align(ref,qseg)[0]; rr=str(a[0]); qq=str(a[1]); ri=qi=-1; mp={}
    for x,y in zip(rr,qq):
        if x!='-': ri+=1
        if y!='-': qi+=1
        if x!='-': mp[ri]=qseg[qi] if y!='-' else '-'
    return mp
refs={'H1N1':next(r['Sequence'] for r in A if r['Entry']=='C3W5S0')[:210],
      'H3N2':next(r['Sequence'] for r in A if r['Entry']=='Q30NP4')[:210],
      'BV':next(r['Sequence'] for r in B if r['Entry']=='Q5V8Z9')[:210]}
pocket=[20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135]
for lab in ['H1N1','H3N2','BV']:
    D=json.load(open(f'/app/analysis/data/ncbi_pa_{lab}_sample.json'))
    clean=[s for s in D['sequences'] if 'X' not in s[:210]]
    counts=collections.Counter(); depths=collections.Counter(); observed=collections.defaultdict(collections.Counter)
    allpos=sorted(set(pocket+[36,38,119,120]))
    for seq in clean:
        m=mapv(refs[lab],seq)
        for p in allpos:
            if p-1 in m:
                depths[p]+=1; observed[p][m[p-1]]+=1
                if m[p-1]!=refs[lab][p-1]: counts[p]+=1
    print(lab,'unique_full_length',len(D['sequences']),'clean_no_X',len(clean),'total_nuccore_hits',D['total_hits'])
    print(' pocket_nonreference',[(p,refs[lab][p-1],dict(observed[p]),depths[p]) for p in pocket if counts[p]])
    print(' key_sites',[(p,refs[lab][p-1],dict(observed[p]),depths[p]) for p in [36,38,119,120]])
