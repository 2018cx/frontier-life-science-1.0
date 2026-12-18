"""Chemical identity and distances from mmCIF coordinates; no docking or fitted affinity."""
import gemmi, numpy as np, csv, json, re
from pathlib import Path
out=Path('analysis/outputs')
cases=[('6JP5','C5U','nifedipine_Cav1.1'),('8HMB','A1AC8','benidipine_Cav1.2'),('8WE8','6UB','amlodipine_Cav1.2')]
rows=[]
for pdb,ligand,label in cases:
 doc=gemmi.cif.read(f'analysis/data/{pdb}.cif')
 model=gemmi.make_structure_from_block(doc.sole_block())
 print('ENTRY',pdb,label)
 for chain in model[0]:
  for res in chain:
   if res.name==ligand:
    print('ligand',chain.name,res.seqid.num,'heavy atoms',sum(a.element.name!='H' for a in res))
    target=[a for a in res if a.element.name!='H']
    contacts=[]
    for ch in model[0]:
     for pr in ch:
      if pr.name==ligand :continue
      # model polymer residues are identified by entity type rather than by amino-acid lookup
      if pr.entity_type !=gemmi.EntityType.Polymer:continue
      protein_index=np.argwhere([ch.name==c.name for c in model[0]])
      best=min((a.pos.dist(b.pos),a.name,b.name,ch.name,pr.seqid.num,pr.name) for a in target for b in pr if b.element.name!='H')
      if best[0]<=6.0:
       contacts.append((best[0],ch.name,pr.seqid.num,pr.name,pr.seqid.icode,best[1],best[2]))
    contacts.sort()
    for distance,chain,num,aa,code,atom_l,atom_p in contacts:
     rows.append({'PDB':pdb,'ligand':ligand,'chain':chain,'residue_number':num,'amino_acid':aa,'min_heavy_atom_distance_A':round(distance,3),'ligand_atom':atom_l,'protein_atom':atom_p})
    print('contacts n<=4',sum(r[0]<=4 for r in contacts),'n<=5',sum(r[0]<=5 for r in contacts),'residues',[(r[2],r[3],round(r[0],3)) for r in contacts])
    break
  else:continue
  break
with open(out/'structural_contacts.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
z=json.load(open('analysis/data/pdb_6JP5_polymer1.json'))
seq=z['entity_poly']['pdbx_seq_one_letter_code_can']
Path('analysis/data/6JP5_alpha1S.fasta').write_text('>rabbit_alpha1S_PDB6JP5\n'+seq+'\n')
print('deposited chain length',len(seq))
