import gemmi,numpy as np
p='/app/analysis/data/structures/3OG7.cif';sf='/app/analysis/data/structures/3OG7-sf.cif'
st=gemmi.read_structure(p)
def calc(omit=False):
 s=st.clone();lig=s[0]['A'].get_ligands()[0]
 if omit:
  for a in lig:a.occ=0
 dc=gemmi.DensityCalculatorX();dc.d_min=s.resolution;dc.rate=1.5;dc.set_grid_cell_and_spacegroup(s);dc.put_model_density_on_grid(s[0])
 return gemmi.transform_map_to_f_phi(dc.grid, half_l=True)
doc=gemmi.cif.read(sf);rb=list(gemmi.as_refln_blocks(doc))[0];mtz0=gemmi.CifToMtz().convert_block_to_mtz(rb);arr=mtz0.array;fo=arr[:,4].astype(float)
def map_for(fg,kind):
 mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
 fc=np.array([fg.get_value(int(h),int(k),int(l)) for h,k,l in arr[:,:3]])
 amp=np.abs(fc);k=(fo*amp).sum()/(amp**2).sum();fc=fc*k
 phase=np.exp(1j*np.angle(fc))
 if kind=='diff':coef=fo*phase-fc
 elif kind=='2fofc':coef=2*fo*phase-fc
 elif kind=='fofc':coef=fo*phase
 f=mtz.add_column('F','F');pcol=mtz.add_column('PHI','P');f.array[:]=np.abs(coef);pcol.array[:]=np.degrees(np.angle(coef))
 mp=mtz.transform_f_phi_to_map('F','PHI',sample_rate=1.5);mp.normalize();return mp,k,np.corrcoef(fo,amp)[0,1]
lig=st[0]['A'].get_ligands()[0];ligpos=[a.pos for a in lig]
protpos=[a.pos for r in st[0]['A'] if r.entity_type==gemmi.EntityType.Polymer for a in r if a.element.name!='H']
for omit in [False,True]:
 fg=calc(omit)
 for kind in ['diff','2fofc','fofc']:
  mp,k,c=map_for(fg,kind)
  lv=np.array([mp.interpolate_value(x) for x in ligpos]);pv=np.array([mp.interpolate_value(x) for x in protpos])
  print('omit',omit,kind,'k',k,'corr',c,'lig mean med >2',lv.mean(),np.median(lv),np.mean(lv>2),'protein mean med >2',pv.mean(),np.median(pv),np.mean(pv>2),'all sd',np.std(mp.array))
