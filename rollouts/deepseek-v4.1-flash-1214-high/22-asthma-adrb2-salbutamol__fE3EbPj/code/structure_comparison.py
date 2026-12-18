import json,numpy as np
# Contact residues in 7DHI (ADRB2-salbutamol), 7DHR (ADRB2-isoprenaline), 7BVQ (ADRB1-carazolol).
out=json.load(open('/app/analysis/output/pdb_compound_contacts.json'))
adrb2_salb={x['residue_seq'] for x in out['7DHI']['contacts']}
adrb2_iso={x['residue_seq'] for x in out['7DHR']['contacts']}
# Parse 7BVQ contacts from CIF on disk
lines=open('/app/analysis/data/7BVQ.cif').read().splitlines(); atoms=[]
for i,l in enumerate(lines):
 if l.strip()=='_atom_site.group_PDB':
  j=i; cols=[]
  while lines[j].startswith('_atom_site.'): cols.append(lines[j].strip().split('.')[1]); j+=1
  while j<len(lines) and lines[j].strip()!='#':
   p=lines[j].split()
   if len(p)>=len(cols): atoms.append(dict(zip(cols,p)))
   j+=1
  break
ligs=[a for a in atoms if a.get('label_comp_id')=='CAU']
rec=[a for a in atoms if a.get('group_PDB')=='ATOM' and a.get('label_alt_id') in ('A','.')]
lxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in ligs]); rxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in rec])
d=np.linalg.norm(lxyz[:,None,:]-rxyz[None,:,:],axis=2); contacts={}
for k,a in enumerate(rec):
 md=float(d[:,k].min())
 if md<=4.5: contacts[(int(a['auth_seq_id']),a['auth_comp_id'])]=md
res={'ADRB2_salbutamol_7DHI_residues':sorted(adrb2_salb),'ADRB2_isoprenaline_7DHR_residues':sorted(adrb2_iso),'ADRB1_carazolol_7BVQ_residues':[list(x) for x in sorted(contacts)],'ADRB2_salbutamol_vs_isoprenaline_jaccard':len(adrb2_salb&adrb2_iso)/len(adrb2_salb|adrb2_iso),'ADRB2_total_4p5A_contacts':len(adrb2_salb),'ADRB1_total_4p5A_contacts':len(contacts)}
print(json.dumps(res,indent=2)); json.dump(res,open('/app/analysis/output/structure_comparison.json','w'),indent=2)
