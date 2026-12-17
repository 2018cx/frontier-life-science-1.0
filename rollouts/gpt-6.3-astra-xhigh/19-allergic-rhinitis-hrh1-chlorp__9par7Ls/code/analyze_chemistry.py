"""Identity, fingerprint comparison, and structure-file checks for chlorpheniramine/H1."""
from pathlib import Path
import requests
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors
import json
R=Path('/app/analysis')
# PUG chemical identity is an independently queryable public compound record; download SDFs are retained here.
for name in ['chlorpheniramine','doxepin','mepyramine','desloratadine','histamine','astemizole']:
    p=R/f'{name}.sdf'
    if not p.exists():
        r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/SDF',timeout=60)
        r.raise_for_status();p.write_bytes(r.content)
# Morgan radius-2, 2048-bit, binary fingerprint Tanimoto is a crude structural-similarity prediction only.
gen=AllChem.GetMorganGenerator(radius=2,fpSize=2048)
ms={n:Chem.SDMolSupplier(str(R/f'{n}.sdf'),removeHs=False)[0] for n in ['chlorpheniramine','doxepin','mepyramine','desloratadine','histamine','astemizole']}
base=gen.GetFingerprint(ms['chlorpheniramine'])
lines=['name\tPubChem_SDF_name\tSMILES\tMW_Da\tRDKit_MolLogP\tMorganR2_2048_Tanimoto_vs_chlorpheniramine']
for n,m in ms.items():
    fp=gen.GetFingerprint(m)
    sim=DataStructs.TanimotoSimilarity(base,fp)
    lines.append(f'{n}\t{m.GetProp("_Name")}\t{Chem.MolToSmiles(m)}\t{Descriptors.MolWt(m):.3f}\t{Descriptors.MolLogP(m):.4f}\t{sim:.6f}')
(R/'chemical_fingerprint_comparison.tsv').write_text('\n'.join(lines)+'\n')
# RCSB ligand query and reference structures are inspected separately from this similarity calculation.
query={'query':{'type':'terminal','service':'text','parameters':{'attribute':'chem_comp.name','operator':'contains_words','value':'chlorpheniramine'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=query,timeout=60)
(R/'rcsb_chlorpheniramine_ligand_search.json').write_text(json.dumps({'status_code':r.status_code,'text':r.text},indent=2)+'\n')
structures=[]
for pdb in ['3RZE','8X5Y','8X63','8X64','8YN2']:
    entry=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=60).json()
    info=entry.get('rcsb_entry_info',{})
    row={'PDB':pdb,'title':entry.get('struct',{}).get('title',''),
         'resolution_A':(info.get('resolution_combined') or [''])[0], 'ligands':[]}
    for eid in entry.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
        ligand=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{eid}',timeout=60).json()
        chem=ligand.get('pdbx_entity_nonpoly',{})
        row['ligands'].append({'entity_id':eid,'comp_id':chem.get('comp_id'),'name':chem.get('name')})
    structures.append(row)
(R/'rcsb_h1_reference_structures.json').write_text(json.dumps(structures,indent=2)+'\n')
print('\n'.join(lines))
print('\nRCSB ligand search HTTP',r.status_code,'response chars',len(r.text),'(204 means no entries for this query)')
for row in structures: print('PDB',row['PDB'],row['resolution_A'],'A; ligands',[(x['comp_id'],x['name']) for x in row['ligands']])
