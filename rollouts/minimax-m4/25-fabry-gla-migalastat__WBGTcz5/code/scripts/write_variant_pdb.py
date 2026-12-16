#!/usr/bin/env python3
"""Write 3S5Y with B-factor set to the number of criteria-provided P/LP records per residue."""
import re,pandas as pd
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBIO import PDBIO, Select
OUT='/app/analysis/results'
cv=pd.read_csv(f'{OUT}/clinvar_gla_classified.tsv',sep='\t')
x=cv[cv.is_mane_small & cv.is_PLP & cv.criteria_provided]
counts={}
for e in x.p_expr.dropna():
 for aa,p in re.findall(r'([A-Z][a-z]{2})(\d+)',e):
  if aa!='Ter': counts[int(p)]=counts.get(int(p),0)+1
s=MMCIFParser(QUIET=True).get_structure('3S5Y','/app/analysis/raw/rcsb_cif/3S5Y.cif')
for chain in s[0]:
 for r in chain:
  if r.id[0]==' ':
   for a in r: a.bfactor=float(counts.get(r.id[1],0))
class Keep(Select):
 def accept_atom(self,a): return True
io=PDBIO(); io.set_structure(s); io.save(f'{OUT}/3S5Y_PLP_variant_load.pdb',Keep())
print('residues with P/LP records',len(counts),'max records',max(counts.values()),'wrote',f'{OUT}/3S5Y_PLP_variant_load.pdb')
