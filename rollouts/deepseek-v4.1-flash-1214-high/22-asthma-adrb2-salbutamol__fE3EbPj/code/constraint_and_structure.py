import json,math,numpy as np
# Summarize structural contacts derived from raw mmCIF coordinates for 7DHI (salbutamol/68H) and 7DHR (isoprenaline/5FW).
out={}
for pdb,lig in [('7DHI','68H'),('7DHR','5FW')]:
 lines=open(f'/app/analysis/data/{pdb}.cif').read().splitlines(); atoms=[]
 for i,l in enumerate(lines):
  if l.strip()=='_atom_site.group_PDB':
   j=i; cols=[]
   while lines[j].startswith('_atom_site.'): cols.append(lines[j].strip().split('.')[1]); j+=1
   while j<len(lines) and lines[j].strip()!='#':
    p=lines[j].split()
    if len(p)>=len(cols): atoms.append(dict(zip(cols,p)))
    j+=1
   break
 ligs=[a for a in atoms if a.get('label_comp_id')==lig]
 rec=[a for a in atoms if a.get('group_PDB')=='ATOM' and a.get('label_alt_id') in ('A','.')]
 lxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in ligs])
 rxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in rec])
 d=np.linalg.norm(lxyz[:,None,:]-rxyz[None,:,:],axis=2)
 contacts={}
 for k,a in enumerate(rec):
  md=float(d[:,k].min())
  if md<=4.5:
   key=(a['auth_seq_id'],a['auth_comp_id'])
   contacts[key]={'min_distance_A':md,'ligand_atom':ligs[int(d[:,k].argmin())]['label_atom_id'],'protein_atom':a['label_atom_id']}
 entries=sorted([{'residue_seq':int(k[0]),'residue':k[1],**v} for k,v in contacts.items()],key=lambda x:x['min_distance_A'])
 out[pdb]={'ligand_code':lig,'ligand_atoms':len(ligs),'n_polymer_atoms':len(rec),'n_contacts_4p5A':len(entries),'contacts':entries}
print(json.dumps(out,indent=2)); json.dump(out,open('/app/analysis/output/pdb_compound_contacts.json','w'),indent=2)
