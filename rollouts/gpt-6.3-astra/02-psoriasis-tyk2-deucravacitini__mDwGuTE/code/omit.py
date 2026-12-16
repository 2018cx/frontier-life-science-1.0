import numpy as np,gemmi as g
from scipy.spatial.transform import Rotation
s=g.read_pdb('p');s.remove_hydrogens();lig=[np.array([a.pos.tolist() for a in r]) for c in s[0] for r in c if r.name=='LB7'];s.remove_ligands_and_waters();r=g.as_refln_blocks(g.cif.read_file('sf'))[0];H=r.make_miller_array();F=r.make_float_array('F_meas_au');D=r.make_d_array();sel=np.isfinite(F)&(D<=6);H=H[sel];F=F[sel];D=D[sel];print(len(F),D.min(),D.max());dc=g.DensityCalculatorX();dc.d_min=2.35;dc.rate=2;dc.set_grid_cell_and_spacegroup(s);dc.put_model_density_on_grid(s[0]);fc=g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(H);delta=np.zeros_like(fc)
for j in np.array_split(D.argsort(),20):
 k=abs(fc[j])@F[j]/(abs(fc[j])@abs(fc[j]));delta[j]=(F[j]-k*abs(fc[j]))*np.exp(1j*np.angle(fc[j]))
mp=g.ComplexAsuData(r.cell,r.spacegroup,H,delta).transform_f_phi_to_map(sample_rate=4);mp.normalize()
for l in lig:
 v=mp.interpolate_position_array(l);R=Rotation.random(2000,random_state=23).as_matrix();rot=(l-l.mean(0))@R+l.mean(0);ctrl=mp.interpolate_position_array(rot.reshape(-1,3)).reshape(len(R),-1).mean(1);print('atoms mean median >2 >3 ctrlmedian 99th >=obs',len(v),v.mean(),np.median(v),sum(v>2),sum(v>3),np.quantile(ctrl,[.5,.99]),sum(ctrl>=v.mean()))
