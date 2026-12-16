from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
from pathlib import Path
import gzip, json, math

parser=MMCIFParser(QUIET=True)
structure=parser.get_structure('6nzp','data/6NZP.cif')
model=structure[0]
# Find complete LB7 copies and calculate contacts to every neighboring protein chain.
results={}
for chain in model:
 for residue in chain:
  if residue.get_resname()!='LB7': continue
  lig=[a for a in residue.get_atoms() if a.element!='H']
  contacts=[]
  for pchain in model:
   for aa in pchain:
    if aa.id[0]!=' ' or aa.get_resname() not in protein_letters_3to1: continue
    best=(999,None,None)
    for la in lig:
     for pa in aa:
      if pa.element=='H': continue
      d=la-pa
      if d<best[0]: best=(d,la.name,pa.name)
    best=(float(best[0]),best[1],best[2])
    if best[0] <= 4.5:
     contacts.append({'chain':aa.get_parent().id,'resid':aa.id[1],'resname':aa.get_resname(),'min_heavy_atom_A':round(best[0],3),'ligand_atom':best[1],'protein_atom':best[2]})
  # contact residues with any atom within 3.2 A are candidates for close binding contacts
  key=f"LB7_{residue.get_parent().id}_{residue.id[1]}"
  results[key]={'ligand_occupancy':[round(float(a.get_occupancy()),3) for a in lig], 'ligand_bfactor_range':[round(float(min(a.get_bfactor() for a in lig)),2),round(float(max(a.get_bfactor() for a in lig)),2)], 'contacts_4p5A':sorted(contacts,key=lambda x:x['min_heavy_atom_A'])}
# structure metadata separately from validation XML
print(json.dumps({k:{'occupancy':sorted(set(v['ligand_occupancy'])),'contact_count':len(v['contacts_4p5A']),'contacts':v['contacts_4p5A']} for k,v in results.items()},indent=2))
Path('results').mkdir(exist_ok=True)
json.dump(results,open('results/contacts.json','w'),indent=2)
