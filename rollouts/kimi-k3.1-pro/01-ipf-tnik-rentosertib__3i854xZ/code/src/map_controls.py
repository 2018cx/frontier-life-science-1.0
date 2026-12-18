import gemmi,numpy as np,pandas as pd
from itertools import product
# Use grid in original space, interpolate unknown cell dims carefully: maps array wraps xyz but pbc positions mapping safe only grid.setup_from.
mtz=gemmi.read_mtz_file('analysis/data/pdb/8ZML_structure_factors.mtz')
# Original coordinate direct factor with same deposition, native map enough. Two maps are deposited (2Fo-Fc) and (mFo-DFc) derived signals using phases from model.
f=mtz.transform_f_phi_to_map('FWT','PHWT',sample_rate=4)
d=mtz.transform_f_phi_to_map('DELFWT','PHDELWT',sample_rate=4)
mean=np.mean(f.array);sd=np.std(f.array);dm=np.mean(d.array);ds=np.std(d.array)
print('FO_USED_DIRECT_CALC',{'mean2FoFc':mean,'sd2FoFc':sd,'mean_residual':dm,'sd_residual':ds})
s=gemmi.read_structure('analysis/data/pdb/8ZML.cif')
rows=[]
for chain in s[0]:
 for res in chain:
  if res.name not in ['A1D8H','HOH']:continue
  for a in res:
   rows.append({'component':res.name,'chain':chain.name,'resnum':res.seqid.num,'atom':a.name,'twoFoFc':(f.interpolate_value(a.pos)-mean)/sd,'FoFc':(d.interpolate_value(a.pos)-dm)/ds,'B':a.b_iso})
r=pd.DataFrame(rows);r.to_csv('analysis/results/8ZML_maps_ligand_water.csv',index=False)
print(r.groupby(['component','chain'])[['twoFoFc','FoFc']].agg(['size','mean','median','min','max']).to_string())
for chain in ['A','B']:
 t=r[(r.component=='A1D8H')&(r.chain==chain)].twoFoFc.to_numpy();w=r[r.component=='HOH'].twoFoFc.to_numpy()
 print('Chain',chain,'t2FoFc mean',t.mean(),'water median percentile',np.mean(w<np.median(t)),'fraction zero-negative',np.mean(t<0),'residual fraction <-2 sigma',np.mean(r[(r.component=='A1D8H')&(r.chain==chain)].FoFc < -2))
# random solvent controls, inside 3.5Å of modelled water oxygen, non-protein line anchors within distance are not density model-proof alone
points=[];rng=np.random.default_rng(492)
waters=np.array([[a.pos.x,a.pos.y,a.pos.z] for c in s[0] for res in c if res.name=='HOH' for a in res])
for q in waters:
 points.extend(q+rng.normal(0,2,(100,3)))
v=(f.interpolate_values(np.array(points,dtype=float)) if False else [f.interpolate_value(gemmi.Position(*x)) for x in points])
v=np.array(v)
print('Solvent controls 2FoFc mean/sigma',v.mean(),v.std(),'quantiles',np.quantile(v,[.01,.25,.5,.75,.99]))
# random positive jittered model positions local test without invoking docking. For empirical distribution need public library no modeling claim.
