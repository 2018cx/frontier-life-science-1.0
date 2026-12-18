import sys, numpy as np, pandas as pd
sys.path.insert(0,'/app/analysis')
from analyze_structures import parse_atom_site
from scipy.spatial.distance import cdist
for pdb in ['1EQG','4PH9']:
 a=parse_atom_site(f'/app/analysis/pdb/{pdb}.cif')
 prot=a[(a.resname!='IBP') & (a.element!='H')]
 ibp=a[a.resname=='IBP']
 print('\n###',pdb)
 for ch in ibp.chain.unique():
  lig=ibp[ibp.chain==ch]; p=prot[prot.chain==ch]
  d=cdist(lig[['x','y','z']],p[['x','y','z']]); md=d.min(0)
  hit=p.loc[md<4.5,['resseq','resname','atom']].copy(); hit['min_distance_A']=md[md<4.5]
  g=hit.groupby(['resseq','resname'],as_index=False)['min_distance_A'].min().sort_values('min_distance_A')
  print('chain',ch,'n_residues<=4.5A',len(g),'n_atoms',len(hit)); print(g.head(20).to_string(index=False))
