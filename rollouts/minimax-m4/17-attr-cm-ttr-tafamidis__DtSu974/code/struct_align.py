from Bio.PDB.MMCIFParser import MMCIFParser
import numpy as np,pandas as pd
from Bio.PDB.Superimposer import Superimposer
from Bio.PDB.Atom import Atom
def get_chain(pdb,chain):
 s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/data/raw/pdb/assembly/{pdb}-assembly1.cif'); return s[0][chain]
def ca(reslist): return [r['CA'] for r in reslist if 'CA' in r]
rows=[]
for pdb in ['3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT']:
 for chain in ['A','B','A-2','B-2']:
  try: c=get_chain(pdb,chain)
  except KeyError: continue
  ref=get_chain('1F41',chain if chain in ['A','B','A-2','B-2'] else 'A')
  # map by residue number
  d={r.id[1]:r for r in ref if r.id[0]==' '}; q={r.id[1]:r for r in c if r.id[0]==' '}
  common=sorted(set(d)&set(q)); A=[d[i]['CA'] for i in common if 'CA' in d[i] and 'CA' in q[i]]; B=[q[i]['CA'] for i in common if 'CA' in d[i] and 'CA' in q[i]]
  if len(A)<10: continue
  sup=Superimposer(); sup.set_atoms(A,B); rms=sup.rms
  rows.append({'pdb':pdb,'chain':chain,'n_common_CA':len(A),'CA_RMSD_vs_1F41_A':rms})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/ttR_chain_rmsd_vs_apo.tsv',sep='\t',index=False);print(df.to_string(index=False))
