#!/usr/bin/env python3
import json, math
import pandas as pd, numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
ROOT='/app/analysis'
D=pd.read_csv(f'{ROOT}/uniprot_human_ec_3_4_21.tsv',sep='\t').fillna('')
kl=json.load(open(f'{ROOT}/uniprot_P03952.json'))['sequence']['value']
domain=kl[390:638]
contacts=pd.read_csv(f'{ROOT}/tables/interface_contacts.tsv',sep='\t')
ab=contacts[contacts.complex.str.startswith('4OG')]
sets=[set(g.antigen_seq) for _,g in ab.groupby('complex')]
cons=sorted(set.intersection(*sets))
print('consensus epitope',cons)
mat=substitution_matrices.load('BLOSUM62')
al=PairwiseAligner();al.mode='local';al.substitution_matrix=mat;al.open_gap_score=-10;al.extend_gap_score=-0.5
rows=[]
for _,r in D.iterrows():
    seq=r.Sequence
    a=al.align(domain,seq)[0]
    mp={}
    for (ts,te),(qs,qe) in zip(*a.aligned):
        for k in range(te-ts):mp[391+ts+k]=qs+k+1
    aligned=sum(te-ts for ts,te in a.aligned[0])
    ident=0;sim=0
    for ti,qi in mp.items():
        if domain[ti-391]==seq[qi-1]:ident+=1
        if mat[domain[ti-391],seq[qi-1]]>0:sim+=1
    ep_ident=0;ep_sim=0;ep_gap=0;ep_aas=[]
    for p in cons:
        q=mp.get(p)
        if q is None:ep_gap+=1;ep_aas.append('-')
        else:
            aa=seq[q-1];ep_aas.append(aa)
            if aa==kl[p-1]:ep_ident+=1
            if mat[kl[p-1],aa]>0:ep_sim+=1
    rows.append(dict(accession=r.Entry,gene=r['Gene Names (primary)'],protein=r['Protein names'],length=r.Length,score=float(a.score),aligned_residues=aligned,coverage=aligned/len(domain),identity=ident/aligned if aligned else np.nan,similarity=sim/aligned if aligned else np.nan,
                     epitope_identity=ep_ident/len(cons),epitope_similarity=ep_sim/len(cons),epitope_gaps=ep_gap,epitope_aa=''.join(ep_aas),epitope_klkb1=''.join(kl[p-1] for p in cons)))
out=pd.DataFrame(rows).sort_values('score',ascending=False)
out.to_csv(f'{ROOT}/tables/protease_selectivity_sequence.tsv',sep='\t',index=False)
print(out[['accession','gene','score','aligned_residues','coverage','identity','similarity','epitope_identity','epitope_similarity','epitope_gaps','epitope_aa']].head(30).to_string(index=False,max_colwidth=80))
print('\nSelected coagulation/plasma proteases')
print(out[out.gene.isin(['KLKB1','F11','F12','PLG','F10','F9','F7','F2','KLK1','KLK3','PRSS1','C1R','C1S','MASP1','MASP2'])][['gene','score','coverage','identity','epitope_identity','epitope_similarity','epitope_gaps','epitope_aa']].to_string(index=False))
