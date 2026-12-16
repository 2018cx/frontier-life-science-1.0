import re,json,math,os
# Extract bempedoic-bound PPAR alpha structure ligand coordinates and contacts (raw PDB coordinates; not ACLY)
cif=open('/app/data/raw/pdb/9T5S.cif',errors='ignore').read().splitlines()
# ligands A1JTY atoms
atoms=[]; prot=[]; chain=None
for l in cif:
 if l.startswith('HETATM'):
  f=l.split(); atom=f[3].strip('"'); elem=f[2]; xyz=[float(f[10]),float(f[11]),float(f[12])]
  if f[5].strip('"')=='A1JTY': atoms.append((atom,xyz,float(f[14]) if len(f)>14 else None))
  elif f[5].strip('"')=='HOH': pass
  else: pass
 elif l.startswith('ATOM'):
  f=l.split(); prot.append((f[3],f[4],f[5],[float(f[10]),float(f[11]),float(f[12])]))
print('bempedoic atoms',len(atoms),'polymer atoms',len(prot))
# contacts within 4A; report residue distance minima
contacts=[]
for a,xyz,b in atoms:
 for atom,res,chain,xyz2 in prot:
  d=math.dist(xyz,xyz2)
  if d<=4.0: contacts.append((d,res,chain,atom,a))
print('contacts <=4A',len(contacts)); print(sorted(contacts)[:20])
# Unique residues
print('unique contacting residues',sorted(set((c[2],c[1]) for c in contacts)))
# Count non-H atoms and carbon tail length / polar atoms
heavy=[a for a in atoms if not a[0].startswith('H')]
print('heavy atoms',len(heavy),'C',sum(a[0].startswith('C') for a in heavy),'O',sum(a[0].startswith('O') for a in heavy))
# Analyze bempedoic compound mapping from PDB chem_comp fields if present
for l in cif:
 if l.startswith('_chem_comp') or 'A1JTY' in l or 'Bempedoic' in l.lower():
  if len(l)<250: print(l[:200])
