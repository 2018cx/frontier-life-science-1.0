import gemmi,json,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
st=gemmi.read_structure(str(root/'7W80.pdb'));st.setup_entities()
result={}
for label,filename in [('2Fo-Fc','7w80_map.ccp4'),('Fo-Fc','7w80_diff.ccp4')]:
 m=gemmi.read_ccp4_map(str(root/filename));m.setup(0.0)
 vals=[]
 for chain in st[0]:
  for res in chain:
   if res.name=='72Q':
    vals += [m.grid.interpolate_value(st.cell.fractionalize(atom.pos)) for atom in res]
 result[label]={'map_raw_mean':float(np.mean(m.grid)),'map_raw_sd':float(np.std(m.grid)),
  'ligand_atom_min':float(np.min(vals)),'ligand_atom_median':float(np.median(vals)),
  'ligand_atom_mean':float(np.mean(vals)),'ligand_atom_max':float(np.max(vals)),
  'ligand_atoms_above_1sd':int((np.asarray(vals)>np.mean(m.grid)+np.std(m.grid)).sum()),
  'ligand_atom_values':vals}
 print(label,result[label])
(root/'map_density.json').write_text(json.dumps(result,indent=2))
