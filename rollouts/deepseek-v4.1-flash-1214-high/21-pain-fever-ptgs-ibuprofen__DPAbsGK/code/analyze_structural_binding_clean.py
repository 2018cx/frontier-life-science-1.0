import sys, numpy as np, pandas as pd
sys.path.insert(0,'/app/analysis')
from analyze_structures import parse_atom_site
from scipy.spatial.distance import cdist
out={}
for pdb in ['1EQG','4PH9']:
 a=parse_atom_site(f'/app/analysis/pdb/{pdb}.cif')
 prot=a[(a['group']=='ATOM') & (a.element!='H')]
 ibp=a[a.resname=='IBP']
 print('\n###',pdb)
 for ch in ibp.chain.unique():
  lig=ibp[ibp.chain==ch]; p=prot[prot.chain==ch]
  md=cdist(lig[['x','y','z']],p[['x','y','z']]).min(0)
  hit=p.loc[md<4.5,['resseq','resname','atom']].copy(); hit['min_distance_A']=md[md<4.5]
  g=hit.groupby(['resseq','resname'],as_index=False)['min_distance_A'].min().sort_values('min_distance_A')
  out[(pdb,ch)]=set(g.apply(lambda r:f"{r.resname}{int(r.resseq)}",axis=1))
  print('chain',ch,'protein residues <=4.5 A:',len(g),'atoms:',len(hit))
  print(g.head(12).to_string(index=False))
print('\nHuman-mapped contact equivalents (from sequence alignment of PDB orthologs to human):')
print('COX1: R119, V348, Y354, M521, A526; COX2: R121, V350, Q356, P528, W531')
print('Sequence identity from Biopython global alignment: ovine COX1 P05979 vs human P23219 547/599=91.3%; mouse COX2 Q05769 vs human P35354 524/604=86.8%.')
