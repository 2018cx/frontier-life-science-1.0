import pandas as pd, os, sys
from rdkit import Chem
from rdkit.Chem import AllChem
sel=pd.read_csv('/app/analysis/results/docking_control_selection.tsv',sep='\t')
out='/app/analysis/docking/control_sdfs'; os.makedirs(out,exist_ok=True)
rows=[]
for row in sel.itertuples(index=False):
    cid=int(row.cid); path=f'{out}/{cid}.sdf'
    try:
        m=Chem.AddHs(Chem.MolFromSmiles(row.smiles))
        params=AllChem.ETKDGv3(); params.randomSeed=20251215; params.numThreads=1
        cids=AllChem.EmbedMultipleConfs(m,numConfs=20,params=params)
        if len(cids)==0: raise RuntimeError('embed failed')
        energies=[]
        if AllChem.MMFFHasAllMoleculeParams(m):
            props=AllChem.MMFFGetMoleculeProperties(m)
            for conf in cids:
                ff=AllChem.MMFFGetMoleculeForceField(m,props,confId=conf)
                ff.Minimize(maxIts=500); energies.append((ff.CalcEnergy(),conf))
            method='MMFF94'
        else:
            for conf in cids:
                ff=AllChem.UFFGetMoleculeForceField(m,confId=conf)
                if ff is None: raise RuntimeError('UFF unavailable')
                ff.Minimize(maxIts=500); energies.append((ff.CalcEnergy(),conf))
            method='UFF'
        energy,best=min(energies)
        m.SetProp('_Name',str(cid)); m.SetProp('cid',str(cid)); m.SetProp('control_group',row.control_group); m.SetProp('smiles',row.smiles); m.SetProp('force_field',method); m.SetProp('conformer_energy',str(energy))
        w=Chem.SDWriter(path); w.write(m,confId=best); w.close()
        rows.append((cid,row.control_group,'ok',method,energy,len(cids)))
    except Exception as e:
        rows.append((cid,row.control_group,'failed',repr(e),None,0))
        print('FAILED',cid,repr(e),flush=True)
    print(rows[-1],flush=True)
pd.DataFrame(rows,columns=['cid','group','status','method','energy','n_conformers']).to_csv('/app/analysis/results/control_conformer_generation.tsv',sep='\t',index=False)
