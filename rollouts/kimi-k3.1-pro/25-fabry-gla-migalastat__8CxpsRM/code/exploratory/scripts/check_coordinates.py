from pathlib import Path
import gemmi
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
b=gemmi.cif.read('/app/data/raw/3S5Y.cif').sole_block()
rows=[]
for t in b.find('_atom_site.', ['label_comp_id','label_atom_id','label_alt_id','Cartn_x','Cartn_y','Cartn_z']):
 rows.append([str(t[i]) for i in range(6)])
print('atom_site rows',len(rows),'first',rows[:3])
# superimpose every offset-31 entity residue directly on P06280
seq=''.join(Path('/app/data/raw/uniprot_P06280.fasta').read_text().splitlines()[1:])
st=gemmi.read_structure('/app/data/raw/3S5Y.cif')
mismatches=[]; observed=[]
for ch in ['A','B']:
 for r in st[0][ch]:
  if r.entity_type.name!='Polymer':continue
  u=r.seqid.num
  aa=gemmi.find_tabulated_residue(r.name).one_letter_code
  if u<=len(seq) and seq[u-1]!=aa.upper():mismatches.append((ch,r.seqid.num,u,r.name,aa,seq[u-1]))
  elif u<=len(seq): observed.append((ch,r.seqid.num,u,aa))
print('chain A/B sequence agreement',len(observed),'mismatches',mismatches[:10])
pdbmap=[]
for i in range(11):pdbmap.append(('O' if i<4 else 'N' if i==4 else 'C',None))
print('ligand states')
for ch in st[0]:
 for r in ch:
  if r.name=='DGJ':print(ch.name,[(a.name,a.occ,a.b_iso,a.element.name) for a in r])
