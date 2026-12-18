# Compute AUC of Vina scores for known CTSS crystallographic ligands vs non-CTSS drug decoys, and compare riluzole
import requests,time,os,glob,re
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
# prepare crystallographic ligand from PDB 1MS6 (BLN), 4P6G (2FZ), 3OVX (O64), 1NQC C4P; use RCSB ideal SDF
L=Path('/app/data/drug/ctss_controls');L.mkdir(exist_ok=True);O=Path('/app/analysis/docking/controls');O.mkdir(exist_ok=True)
for cid in ['C4P','BLN','2FZ','O64']:
 sdf=requests.get(f'https://files.rcsb.org/ligands/view/{cid}_ideal.sdf',timeout=30)
 print(cid,sdf.status_code,len(sdf.content));open(L/(cid+'.sdf'),'wb').write(sdf.content)
 m=Chem.SDMolSupplier(str(L/(cid+'.sdf')),removeHs=False)[0]
 if m is None: print('bad');continue
 mh=Chem.AddHs(Chem.RemoveHs(m));AllChem.EmbedMolecule(mh,randomSeed=42);AllChem.MMFFOptimizeMolecule(mh)
 Chem.MolToMolFile(mh,str(L/(cid+'.mol')))
 import subprocess
 subprocess.run(['/home/agent/.local/bin/mk_prepare_ligand.py','-i',str(L/(cid+'.mol')),'-o',str(O/(cid+'.pdbqt'))],check=True)
 cfg=open('/app/analysis/docking/riluzole_neutral.conf').read().replace('/app/analysis/docking/riluzole_neutral.pdbqt',str(O/(cid+'.pdbqt'))).replace('/app/analysis/docking/riluzole_neutral_out.pdbqt',str(O/(cid+'_out.pdbqt'))).replace('exhaustiveness = 32','exhaustiveness = 4').replace('num_modes = 9','num_modes = 3').replace('cpu = 4','cpu = 1')
 open(O/(cid+'.conf'),'w').write(cfg)
 # run at most 60s
 with open(O/(cid+'.vina.log'),'w') as log:
  try: subprocess.run(['/app/analysis/vina','--config',str(O/(cid+'.conf'))],stdout=log,stderr=log,timeout=90)
  except Exception as e: print(cid,'timeout',e)
