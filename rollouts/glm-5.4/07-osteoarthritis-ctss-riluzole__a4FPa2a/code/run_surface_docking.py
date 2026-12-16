from vina import Vina
import numpy as np,pandas as pd
from pathlib import Path
out=Path('/app/analysis/docking');center=np.load(out/'surface_center.npy')
for lig,exhaust,modes in [('GNQ_crystal',8,5),('riluzole',32,10)]:
 v=Vina(sf_name='vina',cpu=1,seed=20261214,verbosity=0);v.set_receptor(str(out/'receptor.pdbqt'));v.set_ligand_from_file(str(out/f'{lig}.pdbqt'))
 v.compute_vina_maps(center=center.tolist(),box_size=[24,24,24]);v.dock(exhaustiveness=exhaust,n_poses=modes)
 v.write_pose(str(out/f'{lig}_surface.pdbqt'),overwrite=True)
 e=v.energies(n_poses=modes);df=pd.DataFrame(e,columns=['total','inter','intra','torsional','intra_best']);df.insert(0,'pose',range(1,len(df)+1));df.to_csv(out/f'{lig}_surface.csv',index=False)
 print(lig,df.to_string(index=False),flush=True)
