import gemmi,numpy as np,math
p='/app/analysis/data/structures/3OG7.cif';sf='/app/analysis/data/structures/3OG7-sf.cif'
st=gemmi.read_structure(p)
lig=st[0]['A'].get_ligands()[0]
lig_atoms=[a.pos for a in lig if a.element.name!='H']
for a in lig: a.occ=0.0
dc=gemmi.DensityCalculatorX();dc.d_min=st.resolution;dc.rate=1.5;dc.set_grid_cell_and_spacegroup(st);dc.put_model_density_on_grid(st[0])
fg=gemmi.transform_map_to_f_phi(dc.grid)
doc=gemmi.cif.read(sf);rb=list(gemmi.as_refln_blocks(doc))[0];mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
arr=mtz.array;fo=arr[:,4].astype(float)
fc=np.array([fg.get_value(int(h),int(k),int(l)) for h,k,l in arr[:,:3]])
amp=np.abs(fc);k=(fo*amp).sum()/(amp**2).sum();fc*=k
coef=fo*np.exp(1j*np.angle(fc))-fc
print('scale',k,'corr',np.corrcoef(fo,amp)[0,1],'coef summary',np.quantile(np.abs(coef),[0,.01,.5,.99,1]))
fcol=mtz.add_column('FOMIT','F');pcol=mtz.add_column('PHIOMIT','P')
fcol.array[:]=np.abs(coef);pcol.array[:]=np.angle(coef)
mp=mtz.transform_f_phi_to_map('FOMIT','PHIOMIT',sample_rate=1.5)
print('map',mp.nu,mp.nv,mp.nw,'mean',np.mean(mp.array),'sd',np.std(mp.array))
mp.normalize()
vals=np.array([mp.interpolate_value(pos) for pos in lig_atoms])
print('lig vals',vals)
print('mean',vals.mean(),'median',np.median(vals),'frac>2',np.mean(vals>2),'frac>3',np.mean(vals>3))
allv=np.asarray(mp.array).ravel();print('all quantiles',np.quantile(allv,[.5,.9,.95,.99,.999]),'lig percentile mean',(allv<vals.mean()).mean())
