#!/usr/bin/env python3
from pathlib import Path
import json
import ast
import pandas as pd
from Bio import Align
ROOT=Path(__file__).resolve().parents[1]
contacts=pd.read_csv(ROOT/'analysis/tables/mavacamten_contact_positions.csv')
positions=contacts[contacts.deposits.apply(lambda x:len(ast.literal_eval(x))==4)].position.tolist()
assert len(positions)==12, positions
print('recurrent contacts',positions)
h=json.loads((ROOT/'data/raw/P12883_uniprot.json').read_text())['sequence']['value']
b=json.loads((ROOT/'data/raw/Q9BE39_uniprot.json').read_text())['sequence']['value']
print('human/bovine at contacts',[(i,h[i-1],b[i-1],h[i-1]==b[i-1]) for i in positions])
a=Align.PairwiseAligner();a.mode='global';a.open_gap_score=-8;a.extend_gap_score=-.5
for gene in ['P13533','P12882','P13535']:
 s=json.loads((ROOT/'data/raw'/f'{gene}_uniprot.json').read_text())['sequence']['value']
 align=a.align(h,s)[0]
 same=0
 for (hs,he),(ss,se) in zip(*align.aligned):
  same+=sum(h[hs+i]==s[ss+i] for i in range(he-hs))
 aligned=sum(e-bb for bb,e in align.aligned[0])
 lookup={}
 for (hs,he),(ss,se) in zip(*align.aligned):
  for i in range(he-hs):lookup[hs+i+1]=s[ss+i]
 print(gene,'overall identity',same/aligned,'positions',[(i,h[i-1],lookup.get(i)) for i in positions])
print('recurrent human/bovine contact pocket identity',sum(h[i-1]==b[i-1] for i in positions),len(positions))
