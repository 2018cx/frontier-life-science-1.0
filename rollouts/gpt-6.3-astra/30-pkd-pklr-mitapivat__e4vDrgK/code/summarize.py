#!/usr/bin/env python3
"""Summarize downloaded ClinVar records and ligand contacts reproducibly."""
import json, collections
from pathlib import Path
D=Path('/app/data')
records=json.load(open(D/'clinvar_summaries.json'))
disease=[]
for r in records:
    gc=r.get('germline_classification',{})
    traits=[t.get('trait_name','') for t in gc.get('trait_set',[])]
    if any('deficiency of pyruvate kinase' in t.lower() for t in traits):
        disease.append(r)
sigs=collections.Counter(r.get('germline_classification',{}).get('description','') for r in disease)
conseq=collections.Counter(c for r in disease for c in r.get('molecular_consequence_list',[]))
example=[]
for r in disease:
    if r.get('germline_classification',{}).get('description') in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') and len(example)<6:
        example.append({'accession':r.get('accession'),'title':r.get('title'),'classification':r['germline_classification']['description'],'consequence':r.get('molecular_consequence_list',[])})
structures=json.load(open(D/'structure_contacts.json'))
alllig=[]
for s in structures:
    for l in s['ligands']:
        if l['resname']=='WV2': alllig.append({'entry':s['entry'],'protein_atom_pairs_lt4A':l['protein_atom_pairs_lt4A'],'contact_residue_count':len(l['contact_residues_lt4A']),'min_distance_A':l['min_distance_A'],'residues':l['contact_residues_lt4A']})
result={'clinvar_total_pkrl_records':len(records),'clinvar_deficiency_trait_records':len(disease),'deficiency_record_classifications':dict(sigs),'deficiency_molecular_consequences':dict(conseq),'pathogenic_or_likely_examples':example,'structures_with_mitapivat_component_WV2':alllig}
print(json.dumps(result,indent=2))
(D/'compact_results.json').write_text(json.dumps(result,indent=2))
