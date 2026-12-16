exec(open('structure.py').read().split('mp=g.')[0].split('print(len(l))')[0]+'d=coords(l)')
st=g.read_structure('9mgl.cif');st.remove_hydrogens();block=g.as_refln_blocks(g.cif.read('sf.cif'))[0];obs=block.make_float_array('F_meas_au');ds=block.make_d_array();sel=np.isfinite(obs)&(ds<=5);hkl=block.make_miller_array()[sel].copy();obs=obs[sel];ds=ds[sel];print(len(obs));rng=np.random.default_rng(123);rots=Rotation.random(1000,random_state=rng)
for omit in [True,False]:
 model=st[0].clone();c=model['A'];
 if omit:
  for j in reversed(range(len(c))):
   if c[j].name=='A1BLM':del c[j]
 dc=g.DensityCalculatorX();dc.d_min=2.25;dc.rate=2;dc.set_grid_cell_and_spacegroup(st);dc.put_model_density_on_grid(model);fc=g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(hkl);amp=abs(fc);pred=amp.copy()
 for ids in np.array_split(np.argsort(ds),30):pred[ids]*=np.linalg.norm(obs[ids])/np.linalg.norm(amp[ids])
 diff=(obs-pred)*fc/amp;asu=g.ComplexAsuData(st.cell,st.find_spacegroup(),hkl,diff);mp=asu.transform_f_phi_to_map(sample_rate=4);mp.normalize();exec(open('structure.py').read().split('mp.normalize()')[1].split('rng=')[0]);f=level(d);q=np.array([level(r.apply(d-d.mean(0))+d.mean(0)).mean() for r in rots]);print(omit,f.mean(),(f>2).sum(),(f>3).sum(),np.quantile(q,[.5,.95,1]),f.round(1))
