import json
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

DATA=Path('/app/data');OUT=Path('/app/analysis/outputs')
records={};contact_sets={};ligand_coords={}
for pdb,ligand in [('5YLU','HKT'),('5YLV','8WX')]:
    d=MMCIF2Dict(str(DATA/f'{pdb}.cif'))
    cols=['label_atom_id','label_comp_id','label_asym_id','label_entity_id','label_seq_id','auth_asym_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z','type_symbol','pdbx_PDB_model_num']
    a={c:d['_atom_site.'+c] for c in cols}
    idx=[i for i,s in enumerate(a['type_symbol']) if s not in ('H','D') and a['pdbx_PDB_model_num'][i]=='1']
    def xyz(i):return np.array([float(a['Cartn_'+k][i]) for k in 'xyz'])
    protein=[i for i in idx if a['label_entity_id'][i]=='1']
    lig=[i for i in idx if a['label_comp_id'][i]==ligand]
    contacts={}
    for i in lig:
        for j in protein:
            dist=float(np.linalg.norm(xyz(i)-xyz(j)))
            if dist<=4.0:
                key={'auth_chain':a['auth_asym_id'][j],'auth_seq':a['auth_seq_id'][j],'residue':a['label_comp_id'][j]}
                k=(key['auth_chain'],key['auth_seq'],key['residue'])
                contacts.setdefault(k,[]).append(dist)
    rows=[{'auth_chain':k[0],'auth_seq':int(k[1]),'residue':k[2],'min_distance_A':min(v)} for k,v in contacts.items()]
    rows=sorted(rows,key=lambda r:r['min_distance_A'])
    contact_sets[pdb]=set((r['auth_chain'],r['auth_seq'],r['residue']) for r in rows)
    ligand_coords[pdb]=np.array([xyz(i) for i in lig])
    ions=[]
    for i in idx:
        if a['label_comp_id'][i] in ('K','RB','NA'):
            ions.append({'ion':a['label_comp_id'][i],'auth_seq':a['auth_seq_id'][i],'xyz':xyz(i).tolist(),'min_distance_to_ligand_A':float(min(np.linalg.norm(xyz(i)-xyz(j)) for j in lig))})
    records[pdb]={
        'title':d['_struct.title'][0],'method':d['_exptl.method'][0],'resolution_A':float(d['_refine.ls_d_res_high'][0]),
        'ligand_comp_id':ligand,'ligand_heavy_atoms':len(lig),'protein_heavy_atoms':len(protein),'contacts_le_4A':rows,'ions':ions,
        'ligand_centroid':ligand_coords[pdb].mean(axis=0).tolist(),
    }
    pd.DataFrame(rows).to_csv(OUT/f'{pdb}_ligand_contacts.csv',index=False)
shared=sorted(contact_sets['5YLU'] & contact_sets['5YLV'])
union=sorted(contact_sets['5YLU'] | contact_sets['5YLV'])
comparison={
    'shared_contact_residues':[{'chain':c,'seq':int(s),'residue':r} for c,s,r in shared],
    'shared_count':len(shared),'union_count':len(union),'jaccard':len(shared)/len(union),
    'ligand_centroid_distance_A':float(np.linalg.norm(ligand_coords['5YLU'].mean(axis=0)-ligand_coords['5YLV'].mean(axis=0))),
    'minimum_interligand_heavy_atom_distance_A':float(min(np.linalg.norm(x-y) for x in ligand_coords['5YLU'] for y in ligand_coords['5YLV'])),
    'caveat':'These are vonoprazan and SCH28080 structures, not omeprazole. Shared occupancy supports a pump-inhibitor binding site but does not measure omeprazole engagement.',
}
(OUT/'structure_analysis.json').write_text(json.dumps({'structures':records,'comparison':comparison},indent=2))
print(json.dumps(comparison,indent=2))
for pdb in records:
    print(pdb,records[pdb]['title'],'contacts',len(records[pdb]['contacts_le_4A']),'ligand atoms',records[pdb]['ligand_heavy_atoms'])
