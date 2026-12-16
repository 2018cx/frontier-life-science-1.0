from collections import defaultdict
import numpy as np,pandas as pd
lig=[]
for l in open('/app/analysis/docking/riluzole_seed20261214.pdbqt'):
 if l.startswith(('ATOM','HETATM')):
  el=l[77:79].strip()
  if not el:el=l[12:16].strip()[0]
  if not el.upper().startswith(('H','D')):lig.append((l[12:16].strip(),el.upper(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]),l[17:20].strip()))
res=defaultdict(list)
for l in open('/app/analysis/docking/receptor_fixed.pdb'):
 if l.startswith('ATOM') and l[21]=='B':
  el=l[76:78].strip() or l[12:16].strip()[0]
  if not el.upper().startswith(('H','D')):
   res[(int(l[22:26]),l[17:20].strip())].append((l[12:16].strip(),el.upper(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
rows=[]
for (rn,aa),atoms in res.items():
 best=1e9;pair=None
 for ln,le,xyz,lt in lig:
  for an,ae,axyz in atoms:
   dist=np.linalg.norm(xyz-axyz)
   if dist<best:best=dist;pair=(ln,an)
 if best<=5:
  rows.append({'residue_number':rn,'residue':aa,'min_heavy_distance_A':best,'ligand_atom':pair[0],'protein_atom':pair[1],'contact_4A':best<=4,'polar_contact_3_5A':best<=3.5 and ((pair[0][0] in ['N','O'] and pair[1][0] in ['N','O']) or (pair[0][0] in ['N','O'] and pair[1][0]=='S') or (pair[0][0]=='S' and pair[1][0] in ['N','O']))})
d=pd.DataFrame(rows).sort_values('min_heavy_distance_A');d.to_csv('/app/analysis/docking/riluzole_contacts.csv',index=False)
print('CONTACTS <=5A\n',d.to_string(index=False))
print('CATALYTIC\n',d[d.residue_number.isin([25,164,184])].to_string(index=False))
