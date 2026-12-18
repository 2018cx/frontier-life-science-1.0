import gemmi,numpy as np,pandas as pd
mtz=gemmi.read_mtz_file('analysis/data/pdb/8ZML_structure_factors.mtz')
for f,p in [('FC','PHIC'),('FWT','PHWT'),('DELFWT','PHDELWT')]:
 grid=mtz.transform_f_phi_to_map(f,p,sample_rate=4)
 print('map',f,p,'grid',grid.shape,'range',float(np.nanmin(grid.array)),float(np.nanmax(grid.array)))
work=mtz.transform_f_phi_to_map('FWT','PHWT',sample_rate=4)
delta=mtz.transform_f_phi_to_map('DELFWT','PHDELWT',sample_rate=4)
