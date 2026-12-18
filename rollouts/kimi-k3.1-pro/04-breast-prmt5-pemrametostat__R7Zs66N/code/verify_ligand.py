import requests,pathlib,json
from rdkit import Chem
out=pathlib.Path('/app/analysis/structure_9mgl')
urls={'A1BLM.cif':'https://files.rcsb.org/ligands/view/A1BLM.cif','A1BLM_model.sdf':'https://files.rcsb.org/ligands/view/A1BLM_model.sdf','A1BLM_ideal.sdf':'https://files.rcsb.org/ligands/view/A1BLM_ideal.sdf'}
for name,url in urls.items():
 r=requests.get(url,timeout=90);print(name,r.status_code,len(r.content));
 if r.ok:(out/name).write_bytes(r.content)
p='/app/analysis/pemrametostat_pubchem.sdf'
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/90241742/SDF',timeout=60);pathlib.Path(p).write_bytes(r.content)
pub=Chem.SDMolSupplier(p,removeHs=False,sanitize=True)[ ERA:=0 ]
p0=Chem.RemoveHs(pub)
for filename in ['A1BLM_model.sdf','A1BLM_ideal.sdf']:
 ms=[m for m in Chem.SDMolSupplier(str(out/filename),removeHs=False,sanitize=False) if m is not None]
 for i,m in enumerate(ms):
  try:
   m=Chem.RemoveHs(m,sanitize=False);Chem.SanitizeMol(m)
   print(filename,i, 'atoms',m.GetNumAtoms(),Chem.MolToSmiles(m), 'PDB_CAChe_OF',Chem.MolToSmiles(p0), 'same',Chem.MolToSmiles(m)==Chem.MolToSmiles(p0))
  except Exception as e:print(filename,'error',repr(e))
