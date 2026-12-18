import json,numpy as np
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
 # receptor is chain A for 7DHR? Earlier score contacts showed R chain 5; map entity 5 maybe chain A/B? Here polymer enumeration labels had R. Use chain with W109, D113, S203 etc and residue count 413.
 rec=[a for a in atoms if a.get('group_PDB')=='ATOM' and a.get('label_alt_id') in ('A','.')]
 # find chain containing TRP 109 and SER 207
 chains={a['auth_asym_id'] for a in rec}
 chosen=None
 for ch in chains:
  residues={(a['auth_seq_id'],a['auth_comp_id']) for a in rec if a['auth_asym_id']==ch}
  if ('109','TRP') in residues and ('207','SER') in residues and ('312','ASN') in residues: chosen=ch; break
 rec=[a for a in rec if a['auth_asym_id']==chosen]
 lxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in ligs]); rxyz=np.array([[float(a['Cartn_x']),float(a['Cartn_y']),float(a['Cartn_z'])] for a in rec])
 d=np.linalg.norm(lxyz[:,None,:]-rxyz[None,:,:],axis=2); contacts={}
 for k,a in enumerate(rec):
  md=float(d[:,k].min())
  if md<=4.5:
   key=(int(a['auth_seq_id']),a['auth_comp_id']); contacts[key]=min(contacts.get(key,99),md)
 out[pdb]={'receptor_chain':chosen,'n_contacts_4p5A':len(contacts),'residues':sorted(k[0] for k in contacts),'min_contact_A':min(contacts.values())}
print(out); json.dump(out,open('/app/analysis/output/structure_pocket_check.json','w'),indent=2)
