import gemmi,numpy as np
from pathlib import Path
D=Path('/app/data'); b=gemmi.as_refln_blocks(gemmi.cif.read_file(str(D/'8zml-sf.cif')))[0]; s=gemmi.read_structure(str(D/'8zml.cif'))
for amp,phase in [('pdbx_FWT','pdbx_PHWT'),('pdbx_DELFWT','pdbx_DELPHWT')]:
 grid=b.transform_f_phi_to_map(amp,phase,sample_rate=3);grid.normalize(); print('map',amp, 'grid', grid.nu,grid.nv,grid.nw)
 for c in s[0]:
  for r in c:
   if r.name!='A1D8H':continue
   a=[(v.name,grid.interpolate_value(v.pos)) for v in r if not v.element.is_hydrogen];print(c.name,'drug all atom median/min/max Z',np.round([np.median([v for _,v in a]),min(v for _,v in a),max(v for _,v in a)],2),'atom values',[(k,round(v,2)) for k,v in a]);
