import json,zipfile,csv,requests,os
from pathlib import Path
# Save a provenance minimal subset containing every cited raw statistic, not an invented evidence field.
ids=['rs761926','rs2295475','rs12621192','rs1366817']
rows=json.load(open('/app/analysis/tables/urate_XDH_final.json'))
subset=[]
for row in rows[:4]:
 d={k:row[k] for k in ['MarkerName','A1','A2','beta','se','n_total','p_gc','position','consequence']}
 # Ensembl gives ordered alleles but not encoding. preserve literal reported status.
 d['alleles_ensembl']=[x['alleles'] for x in json.load(open('/app/data/raw/ensembl_GRCh37_XDH_variants.json')) if x['id']==row['MarkerName']][0]
 subset.append(d)
json.dump(subset,open('/app/analysis/tables/urate_lead_v4.json','w'),indent=2)
print('URATE lead 4',subset)
print('GC correction p behavior: z test smaller than gc P; only archive P used.')
print('Bonferroni-adjusted P',rows[0]['p_gc']*84)
# Add structure sequence and chemical identity identical at the exact ligand.
human=json.load(open('/app/data/raw/uniprot_P47989.json'));bov=json.load(open('/app/data/raw/3bdj_polymer1.json'))
print('Human XDH seq length',human['sequence']['length'],'PDE sequence',bov['entity_poly']['rcsb_sample_sequence_length'])
print('3BDJ exact chain Mo distances A/B',[i['N8_Mo_angstrom'] for i in json.load(open('/app/analysis/tables/oxypurinol_structure_analysis.json'))['structure']])
print('8J79 exact chain Mo distances',json.load(open('/app/analysis/tables/8J79_ligand_moco_distances.json')))
print('Chemical identity PubChem/PDB',json.load(open('/app/data/raw/rcsb_chemcomp_141.json'))['chem_comp']['formula'],json.load(open('/app/data/raw/rcsb_chemcomp_141.json'))['rcsb_chem_comp_descriptor']['InChIKey'])
# raw SDF download for molecule actual fields
