"""Epitope sequence comparison: prediction only, not binding/selectivity evidence."""
import json,pathlib
from Bio import Align
out=pathlib.Path('/app/analysis')
seq=json.load(open('/app/data/P03952.json'))['sequence']['value']
target=list(range(391,630));ref=''.join(seq[n-1] for n in target)
# Names verified in retrieved UniProt object (P00740 is F9, not OTC P00480)
import requests
r=requests.get('https://rest.uniprot.org/uniprotkb/P00740.json',timeout=60)
r.raise_for_status();pathlib.Path('/app/data/P00740.json').write_bytes(r.content)
accmap={'P03952':'KLKB1','P03951':'F11','P00747':'PLG','P00734':'F2','P00742':'F10','P00740':'F9','P00748':'F12'}
epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
rows=[]
for acc,gene in accmap.items():
 obj=json.load(open('/app/data/'+acc+'.json'));other=obj['sequence']['value']
 name=obj['proteinDescription']['recommendedName']['fullName']['value']
 al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-12;al.extend_gap_score=-1
 a=al.align(ref,other)[0]; mapping={}
 for q1,q2 in a.aligned[0]:
  for s1,s2 in a.aligned[1]:
   if q2!=q1:
    for j in range(q2-q1):mapping[q1+j]=s1+j
 ident=sum(ref[i]==other[j] for i,j in mapping.items())/239
 conserved=[n for n in epitope if n-391 in mapping and seq[n-1]==other[mapping[n-391]]]
 print(acc,gene,name,'length',len(other),'raw_aligned_fractional_identity',round(ident,3),'contact identities',len(conserved),'/',len(epitope))
 print('Catalytic mapped residues',[(n,seq[n-1],other[mapping[n-391]] if n-391 in mapping else '-') for n in [434,483,578]])
 print('Epitope divergent',[(n,seq[n-1],other[mapping[n-391]] if n-391 in mapping else '-') for n in epitope if n not in conserved])
 for n in epitope:
  j=mapping.get(n-391)
  rows.append({'protein_acc':acc,'gene':gene,'protein_name':name,'KLKB1_res':n,'KLKB1_AA':seq[n-1],'other_AA':other[j] if j is not None else None,'other_iso_seqpos':j+1 if j is not None else None,'identical':n in conserved,'domain_identity':ident})
import pandas as pd
pd.DataFrame(rows).to_csv(out/'protease_epitope_alignment.tsv',sep='\t',index=False)
print('This is evolutionary/sequence analysis, not an assay of antibody binding or inhibition to these proteases')
