import gemmi,pandas as pd,numpy as np

def contacts(path,ligand):
 st=gemmi.read_structure(path);st.setup_entities();ns=gemmi.NeighborSearch(st[0],st.cell,4.0).populate();rows=[]
 for chain in st[0]:
  for res in chain:
   if res.name!=ligand:continue
   for atom in res:
    for mark in ns.find_atoms(atom.pos,'\0',radius=4.0):
     # Mark knows original model chain and residue index even when a symmetry transform maps the position.
     protein_chain=st[0][mark.chain_idx]
     if protein_chain.name!=chain.name:continue
     residue=protein_chain[mark.residue_idx]
     if residue.seqid.num>320 or not gemmi.find_tabulated_residue(residue.name).is_amino_acid():continue
     protein_atom=residue[mark.atom_idx]
     rows.append({'auth_chain':chain.name,'auth_residue':residue.name,'auth_resnum':residue.seqid.num,'uniprot_resnum':residue.seqid.num,'auth_atom':protein_atom.name,'lig_atom':atom.name,'distance_A':atom.pos.dist(protein_atom.pos),'label_lig_chain':protein_chain.name,'periodic_image':mark.image_idx})
 return pd.DataFrame(rows).drop_duplicates()
r=contacts('analysis/data/pdb/8ZML.cif','A1D8H');r.to_csv('analysis/results/8ZML_legitimate_contacts.csv',index=False)
for chain,g in r.groupby('auth_chain'):
 print('\nRENTOSERTIB chain',chain,'unique residues 4A',g.auth_resnum.nunique(),'of',len(g),'contacts')
 print(g[(g.lig_atom.isin(['O01','N03','N08','N11','N19','N22','N27']))&(g.distance_A<3.5)].sort_values('distance_A').to_string(index=False))
a=contacts('analysis/data/pdb/7XZR.cif','ANP');a.to_csv('analysis/results/7XZR_ANP_contacts.csv',index=False)
for ch,g in a.groupby('auth_chain'):
 print('ANP',ch,g[g.distance_A<3.5].sort_values('distance_A').to_string(index=False))
