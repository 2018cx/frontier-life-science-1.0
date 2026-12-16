from Bio.PDB import PDBParser
import numpy as np, subprocess, concurrent.futures
spec={'4WSQ':('KSA',405),'4W9X':('3JW',403),'6WTO':('3JW',1203)}
def one(p):
 resn,rn=spec[p];s=PDBParser(QUIET=True).get_structure('x',f'/app/analysis/data/{p}.pdb')[0]['A'];r=[x for x in s if x.id[1]==rn and x.resname==resn][0]
 xyz=np.array([a.coord for a in r if a.element!='H']).mean(axis=0)
 cmd=['/app/analysis/vina','--receptor',f'/app/analysis/data/{p}_patched_rec.pdbqt','--ligand','/app/analysis/data/baricitinib.pdbqt','--center_x',str(xyz[0]),'--center_y',str(xyz[1]),'--center_z',str(xyz[2]),'--size_x','22','--size_y','22','--size_z','22','--exhaustiveness','16','--num_modes','10','--seed','20261216','--cpu','4','--out',f'/app/analysis/results/vina_{p}.pdbqt']
 r=subprocess.run(cmd,capture_output=True,text=True);open(f'/app/analysis/results/vina_{p}.log','w').write(r.stdout+r.stderr);return p,r.returncode,r.stdout.splitlines()[:20]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for z in ex.map(one,spec):print(z)
