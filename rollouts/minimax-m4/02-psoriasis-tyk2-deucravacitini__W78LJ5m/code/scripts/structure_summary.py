import json,re
c=json.load(open('/app/analysis/results/6NZP_contacts.json'))
t=open('/app/analysis/results/6nzp_validation_text.txt').read()
out={'pdb':'6NZP','method':'X-ray diffraction','resolution_A':2.35,'r_work':0.189,'r_free':0.238,
     'ligand':'LB7','protein':'TYK2 residues 580-869 (JH2 pseudokinase construct)',
     'copies':{},'interchain':c['interchain']}
for ch in ['A','B']:
 out['copies'][ch]={'n_contact_residues_4A':c[ch]['n_contact_residues'],
  'ligand_sasa_complex_A2':c[ch]['ligand_sasa_complex_A2'],'ligand_sasa_free_A2':c[ch]['ligand_sasa_free_A2'],
  'buried_fraction':c[ch]['buried_fraction'],'polar_contacts_3p5A':c[ch]['polar_contacts_3p5A']}
# parse wwPDB ligand table rows
for ch,rscc,rsr in re.findall(r'2 LB7 ([AB]) 901 31/31 ([0-9.]+) ([0-9.]+)',t):
 out['copies'][ch]['wwpdb_RSCC']=float(rscc);out['copies'][ch]['wwpdb_RSR']=float(rsr)
out['contact_residue_union']=c['contact_residue_union_labels']
json.dump(out,open('/app/analysis/results/structure_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
