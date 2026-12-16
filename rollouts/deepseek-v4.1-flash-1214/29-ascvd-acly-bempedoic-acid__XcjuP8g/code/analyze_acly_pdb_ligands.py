import glob,os,re,json,math
from collections import Counter,defaultdict
# RCSB CIF nonpolymer comp_id extraction: use _pdbx_entity_nonpoly.comp_id lines starting next line(s)
summary=[]; alllig=Counter(); entries={}
for p in sorted(glob.glob('/app/data/raw/pdb/*.cif')):
 txt=open(p,errors='ignore').read()
 if 'ATP CITRATE LYASE' not in txt.upper() and 'ACLY' not in txt.upper(): continue
 # conservative parse of HETATM column 6? ATOM/HETATM lines in mmCIF: group atom_id . comp_id chain seq_id ...
 ligs=Counter(); waters=0
 for line in txt.splitlines():
  if line.startswith('HETATM'):
   f=line.split()
   if len(f)>=9:
    comp=f[5].strip('"')
    if comp=='HOH': waters+=1
    else: ligs[comp]+=1
 entries[os.path.basename(p)[:-4]]=ligs
 for k,v in ligs.items(): alllig[k]+=v
print('ACLY structures',len(entries),'all ligand atom counts',sum(alllig.values()),'ligand codes',len(alllig))
print('top ligand codes',alllig.most_common(30))
for k,v in sorted(entries.items()):
 if v: print(k,dict(v))
