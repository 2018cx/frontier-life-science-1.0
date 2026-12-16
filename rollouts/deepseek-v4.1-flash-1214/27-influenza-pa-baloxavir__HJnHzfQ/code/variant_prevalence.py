#!/usr/bin/env python3
import json, collections
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def full(rows,is_a):
    out=[]
    for r in rows:
        s=r['Sequence']
        if len(s)>=650 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and s.count('X')<=1 and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name']:
            out.append(r)
    return out
for lab,rows,positions in [('A',full(A,True),[36,38,119]),('B',full(B,False),[36,38,119,120])]:
    c={p:collections.Counter(r['Sequence'][p-1] for r in rows) for p in positions}
    print(lab,'full_length_records',len(rows),'unique_sequences',len({r['Sequence'] for r in rows}))
    for p in positions: print(' pos',p,'counts',dict(c[p]),'depth',sum(c[p].values()))
# NCBI deterministic sample counts from second analysis
for lab in ['H1N1','H3N2','BV']:
    D=json.load(open(f'/app/analysis/data/ncbi_pa_{lab}_sample.json'))
    print('NCBI',lab,'unique_full_length',len(D['sequences']),'total_nuccore_hits',D['total_hits'])
