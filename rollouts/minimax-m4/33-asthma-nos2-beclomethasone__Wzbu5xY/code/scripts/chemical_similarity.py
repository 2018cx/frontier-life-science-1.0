import sys,requests,os,json
sys.path.insert(0,'/app/analysis/scripts');from netutil import install_dns_map;install_dns_map()
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator,Descriptors
ROOT='/app/data/raw/structures';os.makedirs(ROOT,exist_ok=True)
# PubChem structures (allowed identity/structure records).
for cid in [20469,21700,62965]:
 u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=2d'
 r=requests.get(u,timeout=120);print('pubchem',cid,r.status_code,len(r.content));open(f'{ROOT}/CID{cid}.sdf','wb').write(r.content)
# PDBe chemical-component ideal structures.
for h in ['GXR','ITU','AT2','S71','ARG','H4B','HEM']:
 u=f'https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd/{h[0]}/{h}/{h}_ideal.sdf'

 for attempt in range(6):
  try:
   r=requests.get(u,timeout=120);r.raise_for_status();break
  except Exception as e:
   print('retry',h,attempt,type(e).__name__);__import__('time').sleep(2)
 else: raise SystemExit('download failed')
 print('pdbe',h,r.status_code,len(r.content));open(f'{ROOT}/{h}_ideal.sdf','wb').write(r.content)
mols={}
for f in sorted(os.listdir(ROOT)):
 if not f.endswith('.sdf'):continue
 m=Chem.MolFromMolFile(os.path.join(ROOT,f),sanitize=True,removeHs=True)
 print(f,'valid',m is not None,'atoms',m.GetNumAtoms() if m else None,'mw',round(Descriptors.MolWt(m),2) if m else None)
 if m:mols[f[:-4].replace('_ideal','')]=m
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
fps={k:gen.GetFingerprint(v) for k,v in mols.items()}
rows=[]
for drug in ['CID20469','CID21700','CID62965']:
 for lig in ['GXR','ITU','AT2','S71','ARG','H4B','HEM']:
  rows.append(dict(drug=drug,pdb_ligand=lig,tanimoto=DataStructs.TanimotoSimilarity(fps[drug],fps[lig])))
out=__import__('pandas').DataFrame(rows);out.to_csv('/app/analysis/results/beclomethasone_vs_NOS2_PDB_ligand_tanimoto.csv',index=False)
print(out.pivot(index='drug',columns='pdb_ligand',values='tanimoto').round(3).to_string())
print('CID20469 vs GXR',DataStructs.TanimotoSimilarity(fps['CID20469'],fps['GXR']))
