import re,glob,os,math,json
from collections import Counter,defaultdict
# Robust mmCIF atom_site parser
def parse_cif_atoms(path):
 lines=open(path,errors='ignore').read().splitlines(); cols=[]; i=0
 while i<len(lines):
  if lines[i].strip()=='_atom_site.group_PDB':
   j=i
   while j<len(lines) and lines[j].strip().startswith('_atom_site.'):
    cols.append(lines[j].strip()); j+=1
   # Expect loop data after column definitions, possibly comments
   k=j
   while k<len(lines) and (not lines[k].strip() or lines[k].strip().startswith('#') or lines[k].strip()=='loop_'): k+=1
   out=[]
   while k<len(lines) and not lines[k].startswith('#') and not lines[k].strip().startswith('_'):
    s=lines[k].strip()
    if s and not s.startswith('loop_'):
     vals=re.findall(r'"(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\'|\S+',s)
     if len(vals)==len(cols): out.append(dict(zip(cols,vals)))
    k+=1; i=k
   return out
  i+=1
 return out
for xid in ['9T5S','8AXW','7DFZ']:
 a=parse_cif_atoms('/app/data/raw/pdb/'+xid+'.cif'); print('\n',xid,len(a))
 # non-H ligands (excluding water)
 ligs=Counter(z['_atom_site.label_comp_id'].strip('"') for z in a if z['_atom_site.group_PDB']=='HETATM' and z['_atom_site.label_comp_id']!='HOH')
 print('ligs',ligs)
 if xid=='9T5S':
  lig_atoms=[z for z in a if z['_atom_site.label_comp_id'].strip('"')=='A1JTY' and z['_atom_site.type_symbol']!='H']
  prot_atoms=[z for z in a if z['_atom_site.group_PDB']=='ATOM']
  contacts=[]; heavy_contacts=[]
  for l in lig_atoms:
   lx=[float(l['_atom_site.Cartn_x']),float(l['_atom_site.Cartn_y']),float(l['_atom_site.Cartn_z'])]
   for p in prot_atoms:
    px=[float(p['_atom_site.Cartn_x']),float(p['_atom_site.Cartn_y']),float(p['_atom_site.Cartn_z'])]
    d=math.dist(lx,px)
    if d<=4.0:
     chain=p['_atom_site.auth_asym_id'].strip('"'); res=p['_atom_site.auth_comp_id'].strip('"'); num=p['_atom_site.auth_seq_id'].strip('"'); an=p['_atom_site.label_atom_id'].strip('"')
     contacts.append((d,chain,res,num,an,l['_atom_site.label_atom_id'].strip('"')))
     if p['_atom_site.type_symbol']!='H' and d<=4.0: heavy_contacts.append((d,chain,res,num,an,l['_atom_site.label_atom_id'].strip('"')))
  print('heavy atom contacts <=4A',len(heavy_contacts),'unique residues',len(set((x[1],x[2],x[3]) for x in heavy_contacts)))
  byc=defaultdict(list)
  for x in heavy_contacts: byc[(x[1],x[2],x[3])].append(x[0])
  for k,v in sorted(byc.items(), key=lambda kv:min(kv[1])): print(k,round(min(v),2),len(v))
  # proteins residues and chain IDs, presence of PPARalpha? report chains
  print('protein chains',Counter(p['_atom_site.auth_asym_id'].strip('"') for p in prot_atoms))
