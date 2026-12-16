import gzip,xml.etree.ElementTree as ET,json
root=ET.fromstring(gzip.open('data/6nzp_validation.xml.gz','rb').read())
entry=next(e for e in root.iter() if e.tag.endswith('Entry'))
keep=['PDB-resolution','PDB-R','PDB-Rfree','DataCompleteness','clashscore','numMillerIndices','num-free-reflections','percent-free-reflections']
out={'entry':{k:entry.attrib[k] for k in keep if k in entry.attrib},'ligands':[]}
for e in root.iter():
 if e.attrib.get('resname')=='LB7':
  out['ligands'].append({k:e.attrib[k] for k in ['chain','resnum','rscc','rsr','EDIAm','avgoccu','NatomsEDS','mogul_bonds_rmsz','mogul_angles_rmsz'] if k in e.attrib})
print(json.dumps(out,indent=2)); json.dump(out,open('results/validation.json','w'),indent=2)
