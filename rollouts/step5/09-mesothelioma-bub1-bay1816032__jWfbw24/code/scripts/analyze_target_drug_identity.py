import json,numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.PDBParser import PDBParser
D='/app/data';R='/app/analysis/results'
uni=json.load(open(D+'/bub1_uniprot_search.json'))['results'][0]
pdb=json.load(open(D+'/6F7B_polymer_entity_1.json'))
pdbe=json.load(open(D+'/CVQ_pdbe.json'))['CVQ'][0]
construct=pdb['entity_poly']['pdbx_seq_one_letter_code_can']
useq=uni['sequence']['value']
assert construct.startswith('GS') and construct[2:] in useq
start=useq.find(construct[2:])+1
cif=MMCIF2Dict(D+'/6F7B.cif')
st=PDBParser(QUIET=True).get_structure('6F7B',D+'/6F7B.pdb');chain=st[0]['A']
def bstats(residues):
 vals=[a.get_bfactor() for r in residues for a in r.get_atoms() if a.element!='H']
 return {'n_heavy_atoms':len(vals),'mean_B':float(np.mean(vals)),'median_B':float(np.median(vals)),'min_B':float(min(vals)),'max_B':float(max(vals))}
struct=json.load(open(R+'/bay_bub1_structure_summary.json'))
out={
 'compound':'BAY-1816032','status':'preclinical','pdb':'6F7B','ligand_code':'CVQ',
 'ligand_name':pdbe['name'],'ligand_smiles':pdbe['smiles'][0]['name'],'ligand_inchi':pdbe['inchi'],'ligand_inchi_key':pdbe['inchi_key'],
 'formula':pdbe['formula'],'molecular_weight':pdbe['weight'],'formal_charge':pdbe['formal_charge'],'heavy_atoms':pdbe['phys_chem_properties']['num_heavy_atoms'],'HBD':pdbe['phys_chem_properties']['num_hbd'],'HBA':pdbe['phys_chem_properties']['num_hba'],'rotatable_bonds':pdbe['phys_chem_properties']['num_rotatable_bonds'],
 'protein':'human BUB1','uniprot':uni['primaryAccession'],'uniprot_length':len(useq),'construct_length':len(construct),'construct_sequence_match':'GS tag followed by exact UniProt residues %d-%d'%(start,start+len(construct[2:])-1),'construct_start':start,'construct_end':start+len(construct[2:])-1,'pdb_uniprot_ids':pdb['rcsb_polymer_entity_container_identifiers']['uniprot_ids'],
 'method':cif['_exptl.method'][0],'resolution_A':float(cif['_refine.ls_d_res_high'][0]),'R_work':float(cif['_refine.ls_R_factor_R_work'][0]),'R_free':float(cif['_refine.ls_R_factor_R_free'][0]),
 'ligand_B':bstats([[r for r in chain if r.resname=='CVQ'][0]]),'protein_B':bstats([r for r in chain if r.id[0]==' ']),
 'structure_analysis':struct,
 'interpretation':'Direct co-crystal evidence for binding and ATP-pocket occupancy; no solution affinity or functional inhibition measurement in these data.'
}
print(json.dumps(out,indent=2));open(R+'/target_drug_evidence.json','w').write(json.dumps(out,indent=2))
