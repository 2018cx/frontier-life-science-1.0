"""Unrefined difference maps from measured amplitudes, protein-only phases. No deposited phases or Fc."""
from common import A,D,np,pd
import gemmi as g
from scipy.spatial.transform import Rotation
rng=np.random.default_rng(632)
st=g.read_structure(str(D/'6NZP.cif')); b=g.as_refln_blocks(g.cif.read(str(D/'6nzp-sf.cif.gz')))[0]
hkl=b.make_miller_array(); fo=b.make_float_array('F_meas_au'); res=b.make_d_array(); valid=np.isfinite(fo)&(fo>0)&(res<=8.0)
hkl=hkl[valid];fo=fo[valid];res=res[valid]
print('positive measured amplitudes between',res.min(),res.max(),'A:',len(hkl))
lig={c.name:np.array([[a.pos.x,a.pos.y,a.pos.z] for r in c if r.name=='LB7' for a in r if not a.is_hydrogen()]) for c in st[0]}
st.remove_hydrogens(); st.remove_waters();st.remove_ligands_and_waters()
print('after removing non-polymer atoms',[(ch.name,len(ch),sum(r.name=='LB7' for r in ch)) for ch in st[0]])
def difference(st):
 c=g.DensityCalculatorX();c.d_min=2.3;c.rate=2.5;c.set_grid_cell_and_spacegroup(st);c.put_model_density_on_grid(st[0]);f=g.transform_map_to_f_phi(c.grid).get_value_by_hkl(hkl)
 fc=np.abs(f);ph=np.angle(f,deg=True); scaled=fc.copy()
 for ix in np.array_split(np.argsort(res),20): scaled[ix]*=(fc[ix]@fo[ix])/(fc[ix]@fc[ix])
 print('amplitude correlation Fobs:Fc',np.corrcoef(fo,scaled)[0,1],'R amplitude residual',np.abs(fo-scaled).sum()/fo.sum())
 m=g.Mtz(with_base=True);m.spacegroup=b.spacegroup;m.set_cell_for_all(b.cell);m.add_dataset('diff');m.add_column('DF','F');m.add_column('PH','P');m.set_data(np.column_stack([hkl,fo-scaled,ph]).astype('f'));m.update_reso(); den=m.transform_f_phi_to_map('DF','PH',sample_rate=4);den.normalize();return den
out=[]
for model,s in [('omit',st),('full',g.read_structure(str(D/'6NZP.cif')))]:
 grid=difference(s)
 for chain,xyz in lig.items():
  vals=grid.interpolate_position_array(xyz); rots=Rotation.random(1000,random_state=rng).as_matrix();ctr=xyz.mean(0); transformed=(xyz-ctr)@rots+ctr
  rand=grid.interpolate_position_array(np.ascontiguousarray(transformed.reshape(-1,3))).reshape(-1,len(vals)).mean(axis=1)
  row=dict(model=model,chain=chain,n_atoms=len(vals),median_sigma=np.median(vals),mean_sigma=vals.mean(),min_sigma=vals.min(),above_3sigma=int((vals>3).sum()),median_rotation= np.median(rand),max_rotation=rand.max(),n_rotations_ge=int((rand>=vals.mean()).sum()))
  out.append(row);print(row)
pd.DataFrame(out).to_csv(A/'omit_results.csv',index=False)
