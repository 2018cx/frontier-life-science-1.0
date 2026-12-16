import pandas as pd,numpy as np
meta=pd.read_csv('/app/analysis/tables/tafamidis_structure_metadata.tsv',sep='\t')
con=pd.read_csv('/app/analysis/tables/tafamidis_contacts.tsv',sep='\t')
sasa=pd.read_csv('/app/analysis/tables/tafamidis_sasa.tsv',sep='\t')
bf=pd.read_csv('/app/analysis/tables/tafamidis_bfactor.tsv',sep='\t')
# aggregate per pdb
c=con.groupby('pdb').agg(n_ligands=('ligand_chain','size'),mean_contact_residues=('n_contact_residues','mean'),min_contact_residues=('n_contact_residues','min'),max_contact_residues=('n_contact_residues','max'),n_polar=('n_polar_contacts','sum'),contact_chains=('contact_chains',lambda x:';'.join(sorted(set(';'.join(x).split(';')))))).reset_index()
s=sasa.groupby('pdb').agg(mean_buried_fraction=('buried_fraction','mean'),min_buried_fraction=('buried_fraction','min'),max_buried_fraction=('buried_fraction','max'),mean_ligand_sasa_complex=('ligand_sasa_complex','mean')).reset_index()
b=bf.groupby('pdb').agg(mean_ligand_B=('ligand_mean_B','mean'),mean_protein_B=('protein_mean_B','mean'),mean_occupancy=('ligand_occupancy_mean','mean'),min_occupancy=('ligand_occupancy_mean','min'),max_occupancy=('ligand_occupancy_mean','max')).reset_index()
out=meta.merge(c,on='pdb',how='left').merge(s,on='pdb',how='left').merge(b,on='pdb',how='left')
out.to_csv('/app/analysis/tables/tafamidis_structure_summary.tsv',sep='\t',index=False);print(out.to_string(index=False))
