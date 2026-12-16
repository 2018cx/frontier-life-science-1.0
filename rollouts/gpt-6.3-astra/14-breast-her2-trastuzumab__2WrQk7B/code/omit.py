import gemmi as g,numpy as np
from scipy.spatial import cKDTree
r=g.as_refln_blocks(g.cif.read('1n8z-sf.cif'))[0];fo=r.make_float_array('F_meas_au');mask=np.isfinite(fo)&(fo>0);fo=fo[mask];h=r.make_miller_array()[mask];q=r.make_1_d2_array()[mask];print(len(h),r.spacegroup)
s=g.read_structure('1n8z.pdb');s.remove_alternative_conformations();s.remove_ligands_and_waters()
def coords(cs):return np.array([a.pos.tolist() for c in cs for res in s[0][c] for a in res])
for cs,other in [('AB','C'),('C','AB')]:
 t=s.clone();tr=cKDTree(coords(other));xx=[];kept=[]
 for c in t[0]:
  for j in reversed(range(len(c))):
   pos=[a.pos.tolist() for a in c[j]]
   if c.name in cs and min(tr.query(pos)[0])<=4.5:xx.extend(pos);del c[j]
   else:kept.extend(pos)
 dc=g.DensityCalculatorX();dc.d_min=2.52;dc.rate=2;dc.set_grid_cell_and_spacegroup(t);dc.put_model_density_on_grid(t[0]);fc=g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(h);amp=abs(fc);print(cs,len(xx),np.corrcoef(fo,amp)[0,1]);
 for ii in np.array_split(q.argsort(),40):fc[ii]*=np.sqrt(np.sum(fo[ii]**2)/np.sum(amp[ii]**2))
 coef=(fo-abs(fc))*np.exp(1j*np.angle(fc));grid=g.ComplexAsuData(r.cell,r.spacegroup,h,coef).transform_f_phi_to_map(sample_rate=4);grid.normalize();vals=grid.interpolate_position_array(np.array(xx));print('mean median >2sigma fraction',vals.mean(),np.median(vals),(vals>2).mean());print('retained',grid.interpolate_position_array(np.array(kept)).mean());rng=np.random.default_rng(23);u=rng.normal(size=(200,3));u*=8/np.linalg.norm(u,axis=1)[:,None];ctrl=[grid.interpolate_position_array(np.array(xx)+v).mean() for v in u];print('shift mean range',np.min(ctrl),np.max(ctrl))
